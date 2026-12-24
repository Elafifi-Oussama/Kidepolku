"""Checked rigid-water Amber/Sage assembly for an unrestrained docked complex."""

from __future__ import annotations

import io
import math
from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import Any

from ._prepare_protein import _PARAMETERS
from ._solution_openmm import _ion_sites, _SoluteRadii
from .bio._assignment import FIELD, SHA256, _sage
from .bio._graph import chemistry


@dataclass(frozen=True)
class Assembly:
    """Final order is protein, solvent, ions, then ligand in its SDF order."""

    system: Any
    topology: Any
    positions: Any
    box: tuple[float, float, float]
    protein_count: int
    ligand_start: int
    details: dict[str, Any]


def _forces(system: Any) -> dict[str, Any]:
    items = {type(f).__name__: f for f in system.getForces()}
    if len(items) != system.getNumForces() or set(items) - {
        "HarmonicBondForce",
        "HarmonicAngleForce",
        "PeriodicTorsionForce",
        "NonbondedForce",
        "CMMotionRemover",
    }:
        raise ValueError("Unrecognised or repeated force in Amber/Sage assembly.")
    return items


def _append(target: Any, ligand: Any) -> int:
    """Keep intraligand 1–4s and exclusions. Cross terms share Amber's PME force."""
    dst, src = _forces(target), _forces(ligand)
    shift = target.getNumParticles()
    if ligand.getNumConstraints() or not src.keys() <= dst.keys():
        raise ValueError("Expected an unconstrained Sage ligand.")
    a, b = dst["NonbondedForce"], src["NonbondedForce"]
    if b.getNumParticleParameterOffsets() or b.getNumExceptionParameterOffsets():
        raise ValueError("Unsupported ligand parameter offsets.")
    for i in range(ligand.getNumParticles()):
        target.addParticle(ligand.getParticleMass(i))
        a.addParticle(*b.getParticleParameters(i))
    for k in range(b.getNumExceptions()):
        i, j, *values = b.getExceptionParameters(k)
        a.addException(i + shift, j + shift, *values)
    for name, kind, arity in (
        ("HarmonicBondForce", "Bond", 2),
        ("HarmonicAngleForce", "Angle", 3),
        ("PeriodicTorsionForce", "Torsion", 4),
    ):
        if name not in src:
            continue
        force = src[name]
        for k in range(getattr(force, "getNum" + kind + "s")()):
            params = getattr(force, "get" + kind + "Parameters")(k)
            getattr(dst[name], "add" + kind)(
                *(i + shift for i in params[:arity]), *params[arity:]
            )
    return int(shift)


def _ligand(mol: Any, charges: list[float], np: Any) -> tuple[Any, Any]:
    chem = chemistry()
    tk, ff = _sage()
    unit = import_module("openff.units").unit
    ligand = tk.Molecule.from_rdkit(
        mol, hydrogens_are_explicit=True, allow_undefined_stereo=False
    )
    other = ligand.to_rdkit()
    chem.SanitizeMol(other)
    original = chem.Mol(mol)
    for graph in original, other:
        for i, a in enumerate(graph.GetAtoms(), 1):
            a.SetAtomMapNum(i)
    if chem.MolToSmiles(original) != chem.MolToSmiles(other):
        raise ValueError("Sage conversion changed the mapped graph, charge or stereo.")
    for i, a in enumerate(ligand.atoms, 1):
        a.name = f"{a.symbol}{i}"
        a.metadata["residue_name"] = "LIG"
    ligand.partial_charges = np.array(charges) * unit.elementary_charge
    topology = ligand.to_topology()
    system = ff.create_openmm_system(topology, charge_from_molecules=[ligand])
    return topology.to_openmm(), system


def assemble(
    pdb: bytes, mol: Any, charges: list[float], protein_charge: int, seed: int
) -> Assembly:
    """Solvate both partners together, then insert counterions and 0.15 M nominal salt."""
    mm = import_module("openmm")
    app = import_module("openmm.app")
    np = import_module("numpy")
    if version("openmm") != "8.6.1" or version("openff-interchange") != "0.5.5.post1":
        raise RuntimeError("Use the pinned kidepolku[openff] environment.")
    u = mm.unit
    ligand_top, ligand = _ligand(mol, charges, np)
    ligand_xyz = mol.GetConformer().GetPositions() / 10
    protein = app.PDBFile(io.StringIO(pdb.decode("ascii")))
    n = protein.topology.getNumAtoms()
    ligand_q = chemistry().GetFormalCharge(mol)
    total = protein_charge + ligand_q
    if not app.__file__:
        raise RuntimeError("Missing OpenMM data path.")
    data = Path(app.__file__).parent / "data"
    ff = app.ForceField(*(str(data / name) for name in _PARAMETERS))
    dry = ff.createSystem(protein.topology, constraints=app.HBonds)
    _append(dry, ligand)
    model = app.Modeller(protein.topology, protein.positions)
    model.add(ligand_top, ligand_xyz * u.nanometer)
    start = np.array(model.positions.value_in_unit(u.nanometer))
    sides = np.ptp(start, axis=0) + 2.0
    if np.prod(sides) > 270 or np.min(sides) <= 2.0:
        raise ValueError("Use a compact complex with a solvated box up to 270 nm³.")
    model.addSolvent(
        _SoluteRadii(dry),
        model="tip3p",
        boxSize=mm.Vec3(*sides) * u.nanometer,
        neutralize=False,
    )
    xyz = np.array(model.positions.value_in_unit(u.nanometer))
    if not np.allclose(xyz[: len(start)], start, rtol=0, atol=1e-10):
        raise ValueError("Solvation moved the complex.")
    residues = list(model.topology.residues())
    waters = [r for r in residues if r.name == "HOH"]
    if len(waters) * 3 + len(start) != len(xyz) or len(waters) > 9500:
        raise ValueError("Unexpected TIP3P packing or too many waters.")
    pairs = round(0.15 * 0.602214076 * float(np.prod(sides)))
    ions = ["Na"] * (pairs + max(0, -total)) + ["Cl"] * (pairs + max(0, total))
    chosen = _ion_sites(np, xyz, len(start), sides, len(ions), seed)
    positions = xyz[len(start) :: 3][chosen]
    model.delete([r for r in residues if r.name == "LIG"] + [waters[i] for i in chosen])
    ion_top = app.Topology()
    chain = ion_top.addChain()
    for symbol in ions:
        r = ion_top.addResidue(symbol.upper(), chain)
        ion_top.addAtom(symbol.upper(), app.Element.getBySymbol(symbol), r)
    model.add(ion_top, positions * u.nanometer)
    final = ff.createSystem(
        model.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * u.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
        ewaldErrorTolerance=0.0005,
    )
    offset = _append(final, ligand)
    model.add(ligand_top, ligand_xyz * u.nanometer)
    coords = np.array(model.positions.value_in_unit(u.nanometer))
    nb = _forces(final)["NonbondedForce"]
    water_count = len(waters) - len(ions)
    if (
        model.topology.getNumAtoms() != final.getNumParticles()
        or nb.getNumParticles() != len(coords)
        or offset != n + 3 * water_count + len(ions)
        or final.getNumConstraints() != dry.getNumConstraints() + 3 * water_count
        or not np.array_equal(coords[:n], start[:n])
        or not np.array_equal(coords[offset:], ligand_xyz)
        or nb.getNonbondedMethod() != mm.NonbondedForce.PME
    ):
        raise ValueError("Changed complex, water or ion order, constraints or PME.")
    qs = [
        nb.getParticleParameters(i)[0].value_in_unit(u.elementary_charge)
        for i in range(len(coords))
    ]
    if (
        abs(math.fsum(qs)) > 1e-6
        or abs(math.fsum(qs[:n]) - protein_charge) > 1e-6
        or not np.allclose(qs[offset:], charges, rtol=0, atol=1e-8)
        or not np.allclose(
            qs[offset - len(ions) : offset], [1 if z == "Na" else -1 for z in ions]
        )
    ):
        raise ValueError("Unexpected site charges or non-neutral periodic system.")
    details = dict(
        waters=water_count,
        salt_pairs=pairs,
        ions=dict(Counter(ions)),
        sites=len(coords),
        protein_sites=n,
        ligand_sites=len(charges),
        ligand_first_index=offset,
        charge_e=math.fsum(qs),
        protein_charge_e=protein_charge,
        ligand_charge_e=ligand_q,
        parameters={
            **{
                name: sha256((data / name).read_bytes()).hexdigest() for name in _PARAMETERS
            },
            FIELD: SHA256,
        },
        constraints=final.getNumConstraints(),
        ligand_exceptions=_forces(ligand)["NonbondedForce"].getNumExceptions(),
    )
    return Assembly(
        final, model.topology, coords, tuple(sides.tolist()), n, offset, details
    )
