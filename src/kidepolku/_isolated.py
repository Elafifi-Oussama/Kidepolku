"""Nonperiodic OpenMM Reference single point for the V29a assignment."""

import csv
import hashlib
from dataclasses import dataclass
from importlib import import_module
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import Any

from ._engine import fresh, record
from .bio._assignment import PINS, SHA256, Assignment, _model, _verify_charges
from .bio._graph import Conformer, Point, _check_geometry
from .units import Quantity, kJ_per_mol, nm


@dataclass(frozen=True)
class IsolatedPoint:
    """Whole-molecule energy and Cartesian vectors by original mapped atom."""

    directory: Path
    atom_maps: tuple[int, ...]
    energy: Quantity
    forces: tuple[Point, ...]
    energy_kind: str = "total_energy"

    def export_csv(self, path: str | Path) -> Path:
        """Save the whole-system energy once, then forces in mapped atom order."""
        file = Path(path)
        force_unit = kJ_per_mol / nm
        with file.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("observable", "atom_id", "axis", "value", "unit"))
            writer.writerow(
                (
                    "heat_of_formation"
                    if self.energy_kind == "heat_of_formation"
                    else "energy",
                    "",
                    "",
                    self.energy.to(kJ_per_mol).value,
                    "kJ/mol",
                )
            )
            for atom, row in zip(self.atom_maps, self.forces, strict=True):
                for axis, force in zip("xyz", row, strict=True):
                    writer.writerow(
                        ("force", atom, axis, force.to(force_unit).value, "kJ/mol/nm")
                    )
        return file


def build_system(model: Assignment, geometry: Conformer) -> Any:
    """Use the V28 graph charges as a mandatory explicit override with no cutoffs."""
    charges = model.charges
    _verify_charges(charges)
    raw = (geometry.directory / "conformer.sdf").read_bytes()
    if (
        geometry.graph != charges.graph
        or hashlib.sha256(raw).hexdigest() != geometry.sdf_sha256
        or _check_geometry(geometry.graph, raw) != geometry.positions
    ):
        raise ValueError("Geometry identity, SDF hash or coordinates differ.")
    ledger = (model.directory / "ledger.json").read_bytes()
    if hashlib.sha256(ledger).hexdigest() != model.ledger_sha256:
        raise ValueError("Changed parameter ledger.")
    try:
        interchange = version("openff-interchange")
    except PackageNotFoundError as exc:
        raise RuntimeError("Install the optional kidepolku[openff] profile.") from exc
    if interchange != "0.5.5.post1":
        raise ValueError("Use the pinned Interchange version.")
    mol, ff = _model(charges.graph)
    mm = import_module("openmm")
    np = import_module("numpy")
    unit = import_module("openff.units").unit
    mol.partial_charges = (
        np.array([v.value for v in charges.values]) * unit.elementary_charge
    )
    system = ff.create_openmm_system(mol.to_topology(), charge_from_molecules=[mol])
    # Distinct site pairs at graph distances 1, 2 and 3, independent of
    # the number of Fourier terms emitted for each torsion.
    expected_sites, expected_exceptions = {
        "CCO": (9, 33),
        "CC[C@H](C)O": (15, 69),
    }[charges.graph.smiles]
    if (
        system.usesPeriodicBoundaryConditions()
        or system.getNumParticles() != expected_sites
        or len(charges.graph.atom_maps) != expected_sites
        or system.getNumConstraints()
    ):
        raise ValueError("Expected one unconstrained, isolated system in mapped order.")
    (nonbonded,) = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)]
    if (
        nonbonded.getNonbondedMethod() != mm.NonbondedForce.NoCutoff
        or nonbonded.getNumExceptions() != expected_exceptions
    ):
        raise ValueError("Unexpected nonbonded method or exclusions.")
    for i, expected in enumerate(charges.values):
        actual = nonbonded.getParticleParameters(i)[0].value_in_unit(
            mm.unit.elementary_charge
        )
        if abs(actual - expected.value) > 1e-12:
            raise ValueError("Charge override or site order lost.")
    return system


def single_point(
    model: Assignment, geometry: Conformer, output: str | Path | None
) -> IsolatedPoint:
    """Evaluate the same checked model on the OpenMM Reference platform."""
    system = build_system(model, geometry)
    charges = model.charges
    mm = import_module("openmm")
    context = mm.Context(
        system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference")
    )
    context.setPositions([[q.to(nm).value for q in xyz] for xyz in geometry.positions])
    state = context.getState(getEnergy=True, getPositions=True, getForces=True)
    u = mm.unit
    energy = state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
    rows = state.getForces().value_in_unit(u.kilojoule_per_mole / u.nanometer)
    force = kJ_per_mol / nm
    vectors = tuple((x * force, y * force, z * force) for x, y, z in rows)
    out = fresh(output, "isolated")
    for name, obj in (("system", system), ("state", state)):
        (out / f"{name}.xml").write_text(mm.XmlSerializer.serialize(obj))
    record(
        out,
        dict(
            platform="Reference",
            openmm=mm.__version__,
            packages=PINS,
            interchange=version("openff-interchange"),
            graph=charges.graph.provenance,
            offxml_sha256=SHA256,
            ledger_sha256=model.ledger_sha256,
            conformer_sha256=geometry.sdf_sha256,
            charges_sha256=charges.csv_sha256,
            method="isolated, no cutoff, no constraints, Gasteiger override",
            energy_kJ_mol=energy,
            forces_kJ_mol_nm=[list(f) for f in rows],
        ),
        (),
    )
    return IsolatedPoint(out, charges.graph.atom_maps, energy * kJ_per_mol, vectors)
