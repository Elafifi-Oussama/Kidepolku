"""Assign Amber ff14SB parameters to a protein that already has all of its atoms."""

from __future__ import annotations

import io
import math
from dataclasses import dataclass
from importlib import import_module
from typing import Any

FORCE_FIELD = "amber14/protein.ff14SB.xml"
STANDARD = frozenset(
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split()
)
CAPS = frozenset(("ACE", "NME", "NH2"))
# A peptide bond has 0.133 nm. Atoms that are not bonded stay beyond 0.28 nm, so a longer
# distance always means that residues are missing in between.
PEPTIDE = 0.2
_PREPARE = "Prepare this file first with: kidepolku prepare FILE"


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
    try:
        found = app.PDBFile(io.StringIO(pdb.decode("ascii")))
    except UnicodeDecodeError as exc:
        raise ValueError(f"This is no plain PDB file. {_PREPARE}") from exc
    except (ValueError, IndexError, AttributeError) as exc:
        raise ValueError(f"This file is no valid PDB file: {exc}. {_PREPARE}") from exc
    shape = [tuple(row) for row in found.positions.value_in_unit(unit.nanometer)]
    _review(found.topology, shape)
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
        wrong = field.getUnmatchedResidues(found.topology)
        said = _explain(wrong) if wrong else f"ff14SB does not fit this file. {exc}"
        raise ValueError(said) from exc
    atoms = list(found.topology.atoms())
    return Parameters(
        system,
        [a.name for a in atoms],
        [a.element.symbol for a in atoms],
        [_identity(a.residue) for a in atoms],
        shape,
        [(b[0].index, b[1].index) for b in found.topology.bonds()],
    )


def _identity(residue: Any) -> str:
    """Return the chain, the number with its insertion code and the name of a residue."""
    code = residue.insertionCode.strip()
    return f"{residue.chain.id}:{residue.id}{code}:{residue.name}"


def _title(residue: Any) -> str:
    return f"{residue.name} {_identity(residue).rpartition(':')[0]}"


def _review(topology: Any, shape: list[Any]) -> None:
    """Refuse other molecules and bonds across a gap, which a template does not notice."""
    known = STANDARD | CAPS | {"HYP"}
    others = list(dict.fromkeys(r.name for r in topology.residues() if r.name not in known))
    if others:
        raise ValueError(
            f"ff14SB describes amino acids only. This file also has {', '.join(others[:6])}. "
            + _PREPARE
        )
    for a, b in topology.bonds():
        if a.residue is b.residue:
            continue
        distance = math.dist(shape[a.index], shape[b.index])
        if distance > PEPTIDE and {a.name, b.name} == {"C", "N"}:
            first, second = sorted((a.residue, b.residue), key=lambda r: r.index)
            raise ValueError(
                f"The chain is broken between {_title(first)} and {_title(second)}: "
                f"{distance:.2f} nm from C to N. Residues are missing there. "
                "Use a chain without gaps."
            )


def _explain(residues: list[Any]) -> str:
    """Name residues whose atoms fit no template. Missing hydrogens are the usual reason."""
    bare = [r for r in residues if all(a.element.symbol != "H" for a in r.atoms())]
    shown = ", ".join(_title(r) for r in residues[:5]) + (
        f" and {len(residues) - 5} more" if len(residues) > 5 else ""
    )
    reason = "have no hydrogens" if len(bare) == len(residues) else "lack or repeat atoms"
    return f"ff14SB needs every atom, but these residues {reason}: {shown}. {_PREPARE}"
