"""Build missing side chain atoms on a complete backbone.

PDBFixer supplies the shapes of the residues. Its own builder lays the whole template over
the atoms that exist, which mirrors a side chain when few atoms are left: 1UBQ without
side chains came back with D-amino acids. Here every atom is placed from its neighbours by
a rotation that cannot mirror, and turns about single bonds avoid the other atoms.
"""

from __future__ import annotations

import io
import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from functools import cache
from importlib import import_module
from itertools import product
from pathlib import Path
from typing import Any

# Bonds without free rotation that are not part of a ring.
_PLANAR = {("ARG", frozenset({"NE", "CZ"}))}


@dataclass(frozen=True)
class Shape:
    """The heavy atoms of one residue in a typical form, in nm, with its bonds."""

    name: str
    places: dict[str, Any]
    near: dict[str, tuple[str, ...]]
    # Sets of atoms that keep their distances, such as a ring with its neighbours.
    rigid: tuple[frozenset[str], ...]


@cache
def shape(name: str) -> Shape:
    """Read one residue from the templates of PDBFixer."""
    if name == "NH2":  # The amide cap is a single heavy atom without a template.
        return Shape(name, {"N": None}, {"N": ()}, ())
    app = import_module("openmm.app")
    np = import_module("numpy")
    folder = Path(import_module("pdbfixer").__file__ or "").parent / "templates"
    file = app.PDBFile(io.StringIO((folder / f"{name}.pdb").read_text("ascii")))
    nm = import_module("openmm").unit.nanometer
    points = np.array(file.positions.value_in_unit(nm))
    # The usual order: the backbone, then outwards by the Greek letter of the name.
    atoms = sorted(
        file.topology.atoms(),
        key=lambda a: (
            a.name not in ("N", "CA", "C", "O"),
            "ABGDEZH".find(a.name[1:2]),
            a.name[2:],
        ),
    )
    places = {a.name: points[a.index] for a in atoms}
    near: dict[str, list[str]] = {a: [] for a in places}
    for a, b in file.topology.bonds():
        near[a.name].append(b.name)
        near[b.name].append(a.name)
    fixed = [
        (a, b)
        for a in near
        for b in near[a]
        if a < b and ((name, frozenset({a, b})) in _PLANAR or _ring(near, a, b))
    ]
    groups: list[set[str]] = []
    for pair in fixed:
        joined = set(pair)
        for g in [g for g in groups if g & joined]:
            joined |= g
            groups.remove(g)
        groups.append(joined)
    rigid = tuple(frozenset(g | {n for a in g for n in near[a]}) for g in groups)
    return Shape(name, places, {a: tuple(n) for a, n in near.items()}, rigid)


def _ring(near: Mapping[str, Sequence[str]], a: str, b: str) -> bool:
    """Report whether two bonded atoms stay connected without their own bond."""
    seen, queue = {a}, [n for n in near[a] if n != b]
    while queue:
        here = queue.pop()
        if here == b:
            return True
        if here not in seen:
            seen.add(here)
            queue += near[here]
    return False


def missing(name: str, atoms: Sequence[str]) -> list[str]:
    """List the heavy atoms that a residue lacks, in the order of the template."""
    return [a for a in shape(name).places if a not in atoms]


def second_oxygen(np: Any, atoms: Mapping[str, Any]) -> Any:
    """Return the place of OXT, opposite to O in the plane of the carboxylate."""
    axis = atoms["C"] - atoms["CA"]
    axis = axis / np.linalg.norm(axis)
    arm = atoms["O"] - atoms["C"]
    return atoms["C"] + 2 * axis * (arm @ axis) - arm


def handed(np: Any, name: str, atoms: Mapping[str, Any]) -> list[str]:
    """Name the centres whose handedness differs from that of a natural amino acid."""
    centres = {"THR": ["CA", "CB"], "ILE": ["CA", "CB"], "GLY": []}.get(name, ["CA"])
    model = shape(name)
    wrong = []
    for centre in centres:
        around = model.near[centre][:3]
        if centre not in atoms or any(a not in atoms for a in around):
            continue
        real, ideal = (
            np.linalg.det([p[a] - p[centre] for a in around]) for p in (atoms, model.places)
        )
        if real * ideal <= 0:
            wrong.append(centre)
    return wrong


def build(np: Any, name: str, atoms: Mapping[str, Any], others: Any) -> dict[str, Any]:
    """Return places in nm for the missing atoms of one residue. others are fixed points."""
    model = shape(name)
    plan = _plan(model, atoms)
    turns = [
        _turns(np, model, atom, parent, atoms)
        for atom, parent, known in plan
        if len(known) < 2
    ]
    others = others[np.linalg.norm(others - atoms["CA"], axis=1) < 1.4]
    best: dict[str, Any] = {}
    lowest = math.inf
    for angles in product(*turns):
        places = dict(atoms)
        left = iter(angles)
        for atom, parent, known in plan:
            if len(known) > 1:
                places[atom] = _fit(np, model, places, atom, parent, known)
            else:
                places[atom] = _turn(np, model, places, atom, parent, known[0], next(left))
        score = _score(np, model, places, [a for a, _, _ in plan], others)
        if score < lowest - 1e-12:
            best, lowest = places, score
    return {a: best[a] for a, _, _ in plan}


def _plan(model: Shape, atoms: Mapping[str, Any]) -> list[tuple[str, str, list[str]]]:
    """Order the missing atoms outwards. Each has a parent and atoms that fix its place."""
    known = [a for a in model.places if a in atoms]
    left = [a for a in model.places if a not in atoms]
    plan = []
    while left:
        atom, parent = next(
            (a, p) for p in known for a in model.near[p] if a in left
        )  # The parent that was known first is closest to the backbone.
        fixed = [n for n in model.near[parent] if n in known]
        for group in model.rigid:
            if atom in group and parent in group:
                fixed += [a for a in known if a in group and a not in (parent, *fixed)]
        plan.append((atom, parent, fixed))
        known.append(atom)
        left.remove(atom)
    return plan


def _turns(
    np: Any, model: Shape, atom: str, parent: str, atoms: Mapping[str, Any]
) -> list[float]:
    """List turns about one single bond, in degrees from the form of the template."""
    if any(n in atoms for n in model.near[atom] if n != parent):
        # The atom closes a gap, such as sulfur between two carbons of methionine.
        return [15.0 * i for i in range(24)]
    flat = parent.startswith("N")
    if len(model.near[parent]) > 2:
        around = [model.places[n] - model.places[parent] for n in model.near[parent][:3]]
        flat = abs(float(np.linalg.det(around))) < 5e-4
    return [60.0 * i for i in range(6)] if flat else [0.0, 120.0, 240.0]


def _fit(
    np: Any,
    model: Shape,
    places: Mapping[str, Any],
    atom: str,
    parent: str,
    known: Sequence[str],
) -> Any:
    """Turn the template onto the known atoms around the parent. It is never mirrored."""
    ideal = np.array([model.places[a] - model.places[parent] for a in known])
    real = np.array([places[a] - places[parent] for a in known])
    u, _, v = np.linalg.svd(ideal.T @ real)
    sign = np.diag([1.0, 1.0, np.sign(np.linalg.det(u @ v))])
    return places[parent] + (model.places[atom] - model.places[parent]) @ u @ sign @ v


def _turn(
    np: Any,
    model: Shape,
    places: Mapping[str, Any],
    atom: str,
    parent: str,
    before: str,
    degrees: float,
) -> Any:
    """Place an atom by its bond, its angle and a turn about the bond before it."""
    start = next(a for a in model.near[before] if a != parent and a in places)
    frames = [_frame(np, p, start, before, parent) for p in (model.places, places)]
    local = frames[0] @ (model.places[atom] - model.places[parent])
    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    turned = np.array([local[0], c * local[1] - s * local[2], s * local[1] + c * local[2]])
    return places[parent] + turned @ frames[1]


def _frame(np: Any, places: Mapping[str, Any], start: str, before: str, end: str) -> Any:
    """Return right-handed axes along the bond before-end, with start in the plane."""
    x = places[end] - places[before]
    x = x / np.linalg.norm(x)
    y = places[start] - places[before]
    y = y - (y @ x) * x
    y = y / np.linalg.norm(y)
    return np.array([x, y, np.cross(x, y)])


def _score(
    np: Any, model: Shape, places: Mapping[str, Any], new: Sequence[str], others: Any
) -> float:
    """Add up overlaps and broken bonds. Distances only, so the result has no force field."""
    mine = np.array([places[a] for a in new])
    gap = np.linalg.norm(mine[:, None] - others[None], axis=-1)
    total = float((np.clip(0.33 - gap, 0, None) ** 2).sum())
    for i, a in enumerate(new):
        for b in places:
            distance = float(np.linalg.norm(places[a] - places[b]))
            if b in model.near.get(a, ()):
                ideal = float(np.linalg.norm(model.places[a] - model.places[b]))
                total += 50 * (distance - ideal) ** 2
            elif b not in new[: i + 1] and _apart(model, a, b) > 3:
                total += max(0.0, 0.32 - distance) ** 2
    return total


def _apart(model: Shape, a: str, b: str) -> int:
    """Count the bonds between two atoms of one residue, up to four."""
    here, count = {a}, 0
    while b not in here and count < 4:
        here |= {n for x in here for n in model.near.get(x, ())}
        count += 1
    return count
