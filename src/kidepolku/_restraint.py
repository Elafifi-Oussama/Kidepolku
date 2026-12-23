"""Static OpenMM Reference controls for individual harmonic terms."""

import math
from dataclasses import dataclass
from importlib import import_module
from pathlib import Path
from typing import Any

from ._engine import fresh, record
from .molecule import Atom, magnitude
from .system import Box
from .units import Quantity, g_per_mol, kJ_per_mol, nm

Point = tuple[Quantity, Quantity, Quantity]


@dataclass(frozen=True)
class SpringReading:
    """Isolated potential energy and signed Cartesian forces in input order."""

    directory: Path
    energy: Quantity
    forces: tuple[Point, ...]


def _spring(spring: Quantity) -> float:
    k = magnitude(spring, kJ_per_mol / nm**2, "Spring constant")
    if k <= 0:
        raise ValueError("Require a positive spring constant.")
    return k


def _engine() -> Any:
    try:
        return import_module("openmm")
    except ImportError as exc:
        raise RuntimeError("Install kidepolku[openmm] for this single point.") from exc


def _measure(
    output: Path | str | None,
    atoms: tuple[Atom, ...],
    box: Box,
    term: Any,
    parameters: dict[str, object],
) -> SpringReading:
    mm = _engine()
    system = mm.System()
    for atom in atoms:
        if atom.mass is None:
            raise ValueError("Specify each site mass.")
        system.addParticle(atom.mass.to(g_per_mol).value)
    x, y, z = box.lengths_nm
    system.setDefaultPeriodicBoxVectors((x, 0, 0), (0, y, 0), (0, 0, z))
    system.addForce(term)
    context = mm.Context(
        system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference")
    )
    context.setPositions([a.coordinates_nm() for a in atoms])
    state = context.getState(getForces=True, getEnergy=True, getPositions=True)
    u = mm.unit
    energy = float(state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole))
    vectors = state.getForces().value_in_unit(u.kilojoule_per_mole / u.nanometer)
    unit = kJ_per_mol / nm
    forces = tuple(
        (float(a) * unit, float(b) * unit, float(c) * unit) for a, b, c in vectors
    )
    folder = fresh(output, "spring")
    for name, obj in (("system", system), ("state", state)):
        (folder / f"{name}.xml").write_text(mm.XmlSerializer.serialize(obj))
    record(
        folder,
        dict(
            engine="OpenMM",
            version=mm.__version__,
            platform="Reference",
            steps=0,
            elements=[a.symbol for a in atoms],
            box_nm=box.lengths_nm,
            parameters=parameters,
            energy_kJ_mol=energy,
            forces_kJ_mol_nm=[list(f) for f in vectors],
        ),
        (),
    )
    return SpringReading(folder, energy * kJ_per_mol, forces)


def position(
    output: Path | str | None, site: Atom, reference: Point, spring: Quantity, box: Box
) -> SpringReading:
    """Evaluate the nearest periodic image of an explicit Cartesian anchor."""
    k = _spring(spring)
    if len(reference) != 3:
        raise ValueError("Specify three reference coordinates.")
    anchor = tuple(magnitude(q, nm, "Anchor") for q in reference)
    for x, x0, side in zip(site.coordinates_nm(), anchor, box.lengths_nm, strict=True):
        if math.isclose(abs(math.remainder(x - x0, side)), side / 2, rel_tol=1e-12):
            raise ValueError("Ambiguous image at half a box length.")
    mm = _engine()
    term = mm.CustomExternalForce("0.5*k*periodicdistance(x,y,z,x0,y0,z0)^2")
    for name in ("k", "x0", "y0", "z0"):
        term.addPerParticleParameter(name)
    term.addParticle(0, [k, *anchor])
    return _measure(
        output,
        (site,),
        box,
        term,
        dict(method="periodic Cartesian restraint", anchor_nm=anchor, k_kJ_mol_nm2=k),
    )
