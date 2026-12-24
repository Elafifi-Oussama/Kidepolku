"""Fluctuations of the distance between pocket residue Cα atoms."""

from itertools import combinations
from math import dist
from statistics import fmean, pstdev

from . import Row, Window

TITLE = "Cα pair distance fluctuations"
UNIT = "nm"
METHOD = (
    "The timeline gives the straight-line Cα–Cα distance for each residue pair. "
    "The summary is its population standard deviation across the phase. "
    "Rigid motion of the pair leaves this distance unchanged."
)


def measure(window: Window) -> list[Row]:
    """Measure each unordered pair using only the phase frames for statistics."""
    rows = []
    for left, right in combinations(sorted(window.residues), 2):
        i = window.residues[left]["CA"]
        j = window.residues[right]["CA"]
        distances = tuple(dist(frame[i], frame[j]) for frame in window.frames)
        rows.append(
            Row(
                sites=(left, right),
                value=pstdev(distances),
                series=distances,
                details={
                    "reference_nm": dist(window.reference[i], window.reference[j]),
                    "mean_nm": fmean(distances),
                },
            )
        )
    return rows
