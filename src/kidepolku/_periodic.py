"""Orthorhombic nearest-image observables for labelled trajectory sites."""

from __future__ import annotations

import math
from dataclasses import dataclass
from fractions import Fraction
from typing import TYPE_CHECKING

from ._alignment import Selection
from .molecule import magnitude
from .system import Box
from .units import Quantity, nm

if TYPE_CHECKING:
    from .trajectory import Trajectory, TrajectoryFrame


@dataclass(frozen=True)
class Contacts:
    """Unique unordered zero-based pairs with pair-major distances and occupancies."""

    pairs: tuple[tuple[int, int], ...]
    times: tuple[Quantity, ...]
    distances: tuple[tuple[Quantity, ...], ...]
    counts: tuple[int, ...]
    occupancy: tuple[float, ...]
    provenance: dict[str, object]


def check_cells(trace: Trajectory, *groups: Selection) -> None:
    """Require intact periodic axes and stable identities for every selected site."""
    if (
        not trace.frames
        or trace.alignments
        or any(not isinstance(f.box, Box) for f in trace.frames)
    ):
        raise ValueError("Require orthorhombic cells in every frame before fitting.")
    if any(not isinstance(g, Selection) or g.topology != trace.atoms for g in groups):
        raise ValueError("Supply selections with the same ordered atom identities.")


def image(frame: TrajectoryFrame, i: int, j: int) -> tuple[Fraction, ...]:
    """Take the closest displacement j minus i in decimal nm before thresholding."""
    assert frame.box is not None
    result = []
    for a, b, side in zip(
        frame.positions[i], frame.positions[j], frame.box.lengths_nm, strict=True
    ):
        delta = Fraction(str(b.to(nm).value)) - Fraction(str(a.to(nm).value))
        length = Fraction(str(side))
        result.append(delta - length * round(delta / length))
    return tuple(result)


def contacts(
    trace: Trajectory,
    a: Selection,
    b: Selection,
    cutoff: Quantity,
    exclude_same_residue: bool,
) -> Contacts:
    """Count strict contacts once per pair and frame, with explicit residue policy."""
    check_cells(trace, a, b)
    radius = magnitude(cutoff, nm, "Contact cutoff")
    if radius <= 0 or type(exclude_same_residue) is not bool:
        raise ValueError("Specify a positive cutoff and residue exclusion policy.")
    residues = [(atom.chain, atom.resid) for atom in trace.atoms]
    pairs = tuple(
        sorted(
            {
                (min(i, j), max(i, j))
                for i in a.indices
                for j in b.indices
                if i != j and (not exclude_same_residue or residues[i] != residues[j])
            }
        )
    )
    if not pairs:
        raise ValueError("No distinct site pairs remain.")
    distances = []
    counts = []
    limit = Fraction(str(radius)) ** 2
    for i, j in pairs:
        squared = [sum(d * d for d in image(f, i, j)) for f in trace.frames]
        distances.append(tuple(math.sqrt(r2) * nm for r2 in squared))
        counts.append(sum(r2 < limit for r2 in squared))
    return Contacts(
        pairs,
        tuple(f.time for f in trace.frames),
        tuple(distances),
        tuple(counts),
        tuple(n / len(trace.frames) for n in counts),
        dict(
            method="minimum image, strict <, unordered distinct pairs",
            cutoff_nm=radius,
            exclude_same_residue=exclude_same_residue,
            groups=[a.indices, b.indices],
            frames=trace.frame_indices,
            files_sha256=dict(trace.files_sha256),
            transforms=trace.transforms,
            uncertainty="Descriptive counts only.",
        ),
    )
