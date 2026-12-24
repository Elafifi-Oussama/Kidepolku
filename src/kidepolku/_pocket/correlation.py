"""Dynamic cross-correlation of pocket Cα fluctuations."""

from itertools import combinations
from math import fsum, hypot

from . import Row, Window

TITLE = "Cα dynamic cross-correlation"
UNIT = "correlation"
METHOD = (
    "For each pair, sum the dot products of simultaneous Cα displacements from their "
    "phase means and divide by the product of the two displacement norms over all frames. "
    "This phase summary has no timeline and is undefined for a stationary Cα. "
    "The global fit and short sampling can affect these descriptive correlations, "
    "which do not establish causation."
)


def _unit_motion(window: Window, index: int) -> tuple[float, ...] | None:
    # Center offsets to preserve exact zeros for stationary coordinates.
    motion: list[float] = []
    for axis, base in enumerate(window.frames[0][index]):
        offsets = [frame[index][axis] - base for frame in window.frames]
        mean = fsum(offsets) / len(offsets)
        motion.extend(offset - mean for offset in offsets)
    norm = hypot(*motion)
    return tuple(value / norm for value in motion) if norm else None


def measure(window: Window) -> list[Row]:
    """Return one normalized displacement dot product per unordered Cα pair."""
    motions = {
        label: _unit_motion(window, atoms["CA"])
        for label, atoms in sorted(window.residues.items())
    }
    rows = []
    for sites in combinations(motions, 2):
        left, right = motions[sites[0]], motions[sites[1]]
        if left is None or right is None:
            rows.append(
                Row(sites, None, note="At least one Cα is stationary in this phase.")
            )
            continue
        value = fsum(a * b for a, b in zip(left, right, strict=True))
        rows.append(Row(sites, max(-1.0, min(1.0, value))))
    return rows
