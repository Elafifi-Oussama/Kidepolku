"""Assign Amber ff14SB parameters to a protein that already has all of its atoms."""

from __future__ import annotations

import io
from dataclasses import dataclass
from importlib import import_module
from typing import Any

FORCE_FIELD = "amber14/protein.ff14SB.xml"


@dataclass(frozen=True)
class Parameters:
    """The OpenMM system of one protein with the identity of every atom, in file order."""

    system: Any
    names: list[str]
    elements: list[str]
    residues: list[str]
    shape: list[tuple[float, float, float]]
    bonds: list[tuple[int, int]]


def parameters(pdb: bytes) -> Parameters:
    """Match every residue with its template. Nothing is added, moved or left out."""
    app = import_module("openmm.app")
    unit = import_module("openmm").unit
    found = app.PDBFile(io.StringIO(pdb.decode("ascii")))
    field = app.ForceField(FORCE_FIELD)
    try:
        system = field.createSystem(
            found.topology,
            nonbondedMethod=app.NoCutoff,
            constraints=app.HBonds,
            rigidWater=False,
            removeCMMotion=False,
        )
    except ValueError as exc:
        raise ValueError(f"ff14SB does not fit this file. {exc}") from exc
    atoms = list(found.topology.atoms())
    return Parameters(
        system,
        [a.name for a in atoms],
        [a.element.symbol for a in atoms],
        [f"{a.residue.chain.id}:{a.residue.id}:{a.residue.name}" for a in atoms],
        [tuple(row) for row in found.positions.value_in_unit(unit.nanometer)],
        [(b[0].index, b[1].index) for b in found.topology.bonds()],
    )
