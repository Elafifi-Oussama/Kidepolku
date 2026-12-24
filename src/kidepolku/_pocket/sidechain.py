"""Heavy side-chain fluctuations in the globally fitted protein frame."""

import math

from . import Row, Window

TITLE = "Side-chain RMSF"
UNIT = "nm"
METHOD = (
    "Each frame shows the RMS distance of a residue's heavy side-chain atoms "
    "from their own phase means. The summary takes the RMS over all atoms and "
    "frames with equal weight. The global protein fit retains local backbone motion."
)

# Include OpenMM's alternate protein names for O and OXT.
_BACKBONE = frozenset("N CA C O OXT O1 O2 OT OT1 OT2 OCT1 OCT2 OC1 OC2".split())


def measure(window: Window) -> list[Row]:
    """Pool squared displacements across sites and frames within each residue."""
    rows = []
    frames = window.frames
    for label, atoms in sorted(window.residues.items()):
        names = sorted(atoms.keys() - _BACKBONE)
        if not names:
            rows.append(Row((label,), None, note="No heavy side-chain atoms."))
            continue

        centers = {
            atoms[name]: tuple(
                math.fsum(frame[atoms[name]][axis] for frame in frames) / len(frames)
                for axis in range(3)
            )
            for name in names
        }
        msd = tuple(
            math.fsum(math.dist(frame[i], center) ** 2 for i, center in centers.items())
            / len(centers)
            for frame in frames
        )
        rows.append(
            Row(
                (label,),
                math.sqrt(math.fsum(msd) / len(frames)),
                tuple(math.sqrt(x) for x in msd),
                details={"atom_names": names},
            )
        )
    return rows
