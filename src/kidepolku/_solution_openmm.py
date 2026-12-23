"""Translate a one-solute fixed-volume request to OpenFF and OpenMM on CPU."""

from __future__ import annotations

import csv
import hashlib
import math
from dataclasses import asdict, dataclass, replace
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import Any

from ._dcd import finish_map, start_map, write_frame
from ._engine import fresh, record
from ._minimum import minimize
from .bio._assignment import PINS, _sage
from .bio._graph import _gasteiger, chemistry
from .bio._pubchem import _graph
from .solution import _MOLAR_NM3, Solution, SolutionRun
from .trajectory import AtomIdentity
from .units import K, fs, g_per_cm3, kJ_per_mol, mol_per_liter, nm, ps


@dataclass(frozen=True)
class _Packed:
    system: Any
    topology: Any
    positions: Any
    waters: int
    mass: float
    charges: list[float]
    packing_side: float


class _SoluteRadii:
    """Supply the actual isolated Sage nonbonded radii to Modeller.addSolvent."""

    def __init__(self, system: Any) -> None:
        self.system = system

    def createSystem(self, topology: Any, **kwargs: Any) -> Any:
        """Only the solute may be present when OpenMM requests packing radii."""
        if topology.getNumAtoms() != self.system.getNumParticles():
            raise ValueError("Unexpected topology during water packing.")
        return self.system


def _check_system(
    mm: Any, system: Any, charges: list[float], waters: int, side: float
) -> float:
    """Check the final particle order, water model, box, cutoff and total mass."""
    u = mm.unit
    n = len(charges)
    count = n + 3 * waters
    if system.getNumParticles() != count or system.getNumConstraints() != 3 * waters:
        raise ValueError("Unexpected particle or TIP3P constraint count.")
    vectors = system.getDefaultPeriodicBoxVectors()
    for i, vector in enumerate(vectors):
        for j, x in enumerate(vector.value_in_unit(u.nanometer)):
            if not math.isclose(x, side if i == j else 0.0, abs_tol=1e-12):
                raise ValueError("OpenMM box differs from requested volume.")
    forces = system.getForces()
    (nb,) = [f for f in forces if isinstance(f, mm.NonbondedForce)]
    if (
        nb.getNonbondedMethod() != mm.NonbondedForce.PME
        or not math.isclose(nb.getCutoffDistance().value_in_unit(u.nanometer), 0.9)
        or not nb.getUseSwitchingFunction()
        or not math.isclose(nb.getSwitchingDistance().value_in_unit(u.nanometer), 0.8)
        or not nb.getUseDispersionCorrection()
        or sum(isinstance(f, mm.CMMotionRemover) for f in forces) != 1
    ):
        raise ValueError(
            "Unexpected PME, dispersion, switching or centre-of-mass controls."
        )
    expected = charges + [-0.834, 0.417, 0.417] * waters
    mass = []
    for i, q in enumerate(expected):
        actual, sigma, epsilon = nb.getParticleParameters(i)
        if not math.isclose(
            actual.value_in_unit(u.elementary_charge), q, rel_tol=0, abs_tol=1e-10
        ):
            raise ValueError("Changed solute or TIP3P charge order.")
        if i >= n:
            oxygen = (i - n) % 3 == 0
            if not math.isclose(
                epsilon.value_in_unit(u.kilojoule_per_mole), 0.1521 * 4.184 if oxygen else 0
            ) or (oxygen and not math.isclose(sigma.value_in_unit(u.nanometer), 0.31507)):
                raise ValueError("Changed TIP3P dispersion parameters.")
        mass.append(system.getParticleMass(i).value_in_unit(u.dalton))
    distances = {}
    for i in range(n, count, 3):
        distances[i, i + 1] = distances[i, i + 2] = 0.09572
        distances[i + 1, i + 2] = 0.15139006545247014
    for k in range(system.getNumConstraints()):
        a, b, d = system.getConstraintParameters(k)
        if not math.isclose(
            d.value_in_unit(u.nanometer), distances.pop((min(a, b), max(a, b)), -1)
        ):
            raise ValueError("Unexpected water constraint or site indices.")
    return math.fsum(mass)


def _pack(spec: Solution, mm: Any, app: Any, np: Any) -> _Packed:
    toolkit, field = _sage()
    if version("openff-interchange") != "0.5.5.post1" or version("openmm") != "8.6.1":
        raise RuntimeError("Use the pinned kidepolku[openff] profile.")
    unit = import_module("openff.units").unit
    chem = chemistry()
    graph = chem.AddHs(_graph(spec.origin))
    n = graph.GetNumAtoms()
    for i, atom in enumerate(graph.GetAtoms(), 1):
        atom.SetAtomMapNum(i)
    charges = _gasteiger(graph, tuple(range(1, n + 1)), 0.0)
    for atom in graph.GetAtoms():
        atom.SetAtomMapNum(0)
    solute = toolkit.Molecule.from_rdkit(
        graph, hydrogens_are_explicit=True, allow_undefined_stereo=False
    )
    # Compare both graphs under the same aromaticity convention, retaining
    # indices so a bond-order change cannot hide behind canonical atom ordering.
    converted = solute.to_rdkit()
    chem.SanitizeMol(converted)
    for mol in (converted, graph):
        for i, atom in enumerate(mol.GetAtoms(), 1):
            atom.SetAtomMapNum(i)
    if (
        tuple(a.symbol for a in solute.atoms)
        != tuple(a.symbol for a in spec.molecule.atoms)
        or chem.MolToSmiles(converted) != chem.MolToSmiles(graph)
        or {frozenset((b.atom1_index, b.atom2_index)) for b in solute.bonds}
        != {frozenset((b.i, b.j)) for b in spec.molecule.bonds}
    ):
        raise ValueError("OpenFF changed the solute identity, connectivity or order.")
    for i, atom in enumerate(solute.atoms, 1):
        atom.name = f"{atom.symbol}{i}"
        atom.metadata["residue_name"] = "LIG"
    solute.partial_charges = np.array(charges) * unit.elementary_charge
    water = toolkit.Molecule.from_smiles("O")
    topology = solute.to_topology()
    isolated = field.create_openmm_system(topology, charge_from_molecules=[solute])
    solute_mass = math.fsum(
        isolated.getParticleMass(i).value_in_unit(mm.unit.dalton) for i in range(n)
    )
    water_mass = math.fsum(a.mass.m_as(unit.dalton) for a in water.atoms)
    side = spec.side.to(nm).value
    target = spec.density.to(g_per_cm3).value * 1000 * _MOLAR_NM3 * side**3
    waters = round((target - solute_mass) / water_mass)
    if waters <= 0:
        raise ValueError("No room for water at the requested density.")
    # Centre the solute, pack a whole number of waters, then translate each
    # water as a rigid unit to set the exact volume before clash relaxation.
    xyz = np.array([a.coordinates_nm() for a in spec.molecule.atoms])
    xyz += (side - xyz.max(axis=0) - xyz.min(axis=0)) / 2
    model = app.Modeller(topology.to_openmm(), xyz * mm.unit.nanometer)
    model.addSolvent(
        _SoluteRadii(isolated), model="tip3p", numAdded=waters, neutralize=False
    )
    elements = [a.element.symbol for a in model.topology.atoms()]
    if elements != [a.symbol for a in spec.molecule.atoms] + ["O", "H", "H"] * waters:
        raise ValueError("Wrong solvent count or OpenMM atom order.")
    pack_side = float(
        model.topology.getUnitCellDimensions().value_in_unit(mm.unit.nanometer)[0]
    )
    positions = np.array(model.positions.value_in_unit(mm.unit.nanometer))
    groups = positions[n:].reshape(waters, 3, 3)
    groups += (side / pack_side - 1) * (groups[:, 0:1, :] - side / 2)
    model.topology.setUnitCellDimensions(mm.Vec3(side, side, side) * mm.unit.nanometer)
    all_sites = toolkit.Topology.from_molecules([solute] + [water] * waters)
    all_sites.box_vectors = np.eye(3) * side * unit.nanometer
    system = field.create_openmm_system(all_sites, charge_from_molecules=[solute])
    mass = _check_system(mm, system, charges, waters, side)
    if abs(mass - target) > 0.5 * water_mass + 1e-6:
        raise ValueError("Final cell mass is outside the nearest-water rounding bound.")
    return _Packed(system, model.topology, positions, waters, mass, charges, pack_side)


def _labels(app: Any, path: Path, topology: Any, positions: Any) -> list[dict[str, Any]]:
    # PDB TER records occupy serials. Bind the actual labelled rows to the
    # ordered atoms and retain the serial gap in the DCD sidecar.
    with path.open("x", encoding="ascii") as stream:
        app.PDBFile.writeFile(topology, positions, stream)
    rows = (r for r in path.read_text().splitlines() if r.startswith(("ATOM  ", "HETATM")))
    labels = []
    for row, atom in zip(rows, topology.atoms(), strict=True):
        site = AtomIdentity(
            int(row[6:11]),
            row[12:16].strip(),
            row[76:78].strip(),
            row[21],
            int(row[22:26]),
            row[17:20].strip(),
        )
        if (site.name, site.element, site.resname) != (
            atom.name,
            atom.element.symbol,
            atom.residue.name,
        ):
            raise ValueError("PDB writer changed the solution site order or names.")
        labels.append(asdict(site))
    return labels


def _check_geometry(spec: Solution, positions: Any) -> None:
    atoms = [
        replace(atom, position=tuple(float(x) * nm for x in positions[i]))
        for i, atom in enumerate(spec.molecule.atoms)
    ]
    spec.origin.check_geometry(replace(spec.molecule, atoms=atoms))


def run(
    spec: Solution,
    directory: str | Path | None,
    kelvin: float,
    dt: float,
    steps: int,
    stride: int,
) -> SolutionRun:
    """Write the actual force field, relaxation evidence and fixed-cell NVT series."""
    try:
        mm = import_module("openmm")
        app = import_module("openmm.app")
        np = import_module("numpy")
    except ImportError as exc:
        raise RuntimeError("Install the optional kidepolku[openff] profile.") from exc
    box = _pack(spec, mm, app, np)
    out = fresh(directory, "openmm-solution")
    u = mm.unit
    energy = u.kilojoule_per_mole
    n = box.system.getNumParticles()
    dof = 3 * n - box.system.getNumConstraints() - 3
    gas = u.MOLAR_GAS_CONSTANT_R.value_in_unit(energy / u.kelvin)
    side = spec.side.to(nm).value
    volume = side**3
    concentration = 1 / (volume * _MOLAR_NM3)
    density = box.mass * concentration / 1000
    integrator = mm.LangevinMiddleIntegrator(
        kelvin * u.kelvin, 1 / u.picosecond, dt * u.picosecond
    )
    integrator.setRandomNumberSeed(spec.seed + 1)
    integrator.setConstraintTolerance(1e-6)
    cpu = mm.Platform.getPlatformByName("CPU")
    ctx = mm.Context(
        box.system, integrator, cpu, {"Threads": "1", "DeterministicForces": "true"}
    )
    ctx.setPositions(box.positions * u.nanometer)
    ctx.applyConstraints(1e-6)

    def save(name: str, obj: Any) -> None:
        (out / name).write_text(mm.XmlSerializer.serialize(obj), encoding="utf-8")

    save("system.xml", box.system)
    save("integrator.xml", integrator)
    packed = ctx.getState(getPositions=True, getEnergy=True)
    save("packed.xml", packed)
    before = packed.getPotentialEnergy().value_in_unit(energy)
    if not math.isfinite(before):
        raise ValueError("Nonfinite packed energy.")
    report = minimize(ctx, cap=500, tolerance=50 * kJ_per_mol / nm)
    if not report.passes or report.passes[-1] >= report.cap:
        raise ValueError(
            "Final packing relaxation pass unresolved. Review the initial geometry and density."
        )
    ctx.applyConstraints(1e-6)
    ctx.setVelocitiesToTemperature(kelvin * u.kelvin, spec.seed + 2)
    # CMMotionRemover acts at integration steps. Remove the initial drift too
    # because the step-zero temperature already excludes these three modes.
    velocities = ctx.getState(getVelocities=True).getVelocities(asNumpy=True)
    speed = u.nanometer / u.picosecond
    values = velocities.value_in_unit(speed)
    masses = [box.system.getParticleMass(i).value_in_unit(u.dalton) for i in range(n)]
    ctx.setVelocities((values - np.average(values, axis=0, weights=masses)) * speed)
    ctx.applyVelocityConstraints(1e-6)
    initial = ctx.getState(getPositions=True, getVelocities=True, getEnergy=True)
    after = initial.getPotentialEnergy().value_in_unit(energy)
    if not math.isfinite(after) or after >= before:
        raise ValueError("Packing relaxation did not lower the potential energy.")
    save("initial.xml", initial)
    labels = _labels(app, out / "system.pdb", box.topology, initial.getPositions())
    with (out / "solute.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("serial", "site", "element", "charge_e", "x_nm", "y_nm", "z_nm"))
        for i, q in enumerate(box.charges):
            label = labels[i]
            writer.writerow(
                (
                    label["serial"],
                    label["name"],
                    label["element"],
                    q,
                    *spec.molecule.atoms[i].coordinates_nm(),
                )
            )

    times, temperatures, potential, kinetic = [], [], [], []
    path = out / "trajectory.dcd"
    mapping_path = out / "trajectory.dcd.atoms.json"
    with (
        path.open("xb") as binary,
        mapping_path.open("x", encoding="ascii") as mapping,
        (out / "samples.csv").open("x", newline="") as table,
    ):
        writer = csv.writer(table)
        writer.writerow(
            ("step", "time_ps", "temperature_K", "potential_kJ_mol", "kinetic_kJ_mol")
        )
        dcd = app.DCDFile(
            binary, box.topology, dt * u.picosecond, firstStep=0, interval=stride
        )
        start_map(mapping, labels, (dt * ps).to(fs).value, stride)
        for step in range(0, steps + 1, stride):
            if step:
                integrator.step(stride)
            state = ctx.getState(
                getPositions=True,
                getVelocities=step == steps,
                getEnergy=True,
                enforcePeriodicBox=False,
            )
            xyz = state.getPositions(asNumpy=True).value_in_unit(u.nanometer)
            pe = state.getPotentialEnergy().value_in_unit(energy)
            ke = state.getKineticEnergy().value_in_unit(energy)
            temp = 2 * ke / (dof * gas)
            stamp = state.getTime().value_in_unit(u.picosecond)
            if not math.isclose(stamp, step * dt, rel_tol=1e-7, abs_tol=1e-12):
                raise ValueError("OpenMM clock differs from requested sample time.")
            times.append(step * dt * ps)
            temperatures.append(temp * K)
            potential.append(pe * kJ_per_mol)
            kinetic.append(ke * kJ_per_mol)
            if step in (0, steps):
                _check_geometry(spec, xyz)
            if step == steps:
                save("final.xml", state)
            writer.writerow((step, step * dt, temp, pe, ke))
            write_frame(dcd, mapping, step, xyz, (side, side, side))
        finish_map(path, mapping)

    result = SolutionRun(
        out,
        box.waters,
        n,
        spec.side,
        concentration * mol_per_liter,
        density * g_per_cm3,
        report,
        tuple(times),
        tuple(temperatures),
        tuple(potential),
        tuple(kinetic),
    )
    if not app.__file__:
        raise RuntimeError("Missing TIP3P packing template.")
    water_template = Path(app.__file__).parent / "data" / "tip3p.pdb"
    record(
        out,
        dict(
            parameters=spec.parameters,
            engine="OpenMM",
            platform="CPU",
            threads=1,
            versions=dict(
                PINS, openmm=version("openmm"), interchange=version("openff-interchange")
            ),
            water_template_sha256=hashlib.sha256(water_template.read_bytes()).hexdigest(),
            packing="OpenMM Modeller, nearest water count, translate water centres by oxygen before relaxation",
            packing_side_nm=box.packing_side,
            atom_count=n,
            water_count=box.waters,
            mass_g_per_mol=box.mass,
            density_g_per_cm3=density,
            concentration_mol_per_L=concentration,
            minimization=report.record(),
            packed_kJ_per_mol=before,
            relaxed_kJ_per_mol=after,
            electrostatics="PME",
            cutoff_nm=0.9,
            lj_switch_nm=0.8,
            dispersion_correction=True,
            integrator="LangevinMiddle",
            friction_per_ps=1,
            ensemble="NVT",
            temperature_K=kelvin,
            timestep_ps=dt,
            steps=steps,
            stride_steps=stride,
            trajectory_mapping=mapping_path.name,
            integrator_seed=spec.seed + 1,
            velocity_seed=spec.seed + 2,
            degrees_of_freedom=dof,
            centre_of_mass="Subtract initial mass-weighted velocity, then OpenMM CMMotionRemover",
            discarded_samples=0,
            trajectory_unit="angstrom",
            warning="Packing relaxation only. Check minimization status and stationarity before averaging.",
        ),
        (),
    )
    return result
