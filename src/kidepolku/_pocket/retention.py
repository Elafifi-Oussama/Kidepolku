"""Retention of step-zero heavy-atom contacts with the ligand."""

from math import dist
from statistics import fmean

from . import Row, Window

TITLE = "Ligand contact retention"
UNIT = "fraction"
_CUTOFF_NM = 0.40
METHOD = (
    "For each residue, select heavy-atom pairs with the ligand at most 0.40 nm "
    "apart at step zero. Each frame shows the fraction of those pairs at most "
    "0.40 nm apart, including recovered contacts. The summary is the phase mean. "
    "Retention is undefined without step-zero contacts."
)


def measure(window: Window) -> list[Row]:
    """Track the original atom pairs independently in each saved frame."""
    rows = []
    for label, atoms in sorted(window.residues.items()):
        pairs = [
            (i, j)
            for i in sorted(atoms.values())
            for j in window.ligand
            if dist(window.reference[i], window.reference[j]) <= _CUTOFF_NM
        ]
        details = {
            "cutoff_nm": _CUTOFF_NM,
            "reference_pairs": [
                {"residue_serial": window.serials[i], "ligand_serial": window.serials[j]}
                for i, j in pairs
            ],
        }
        if not pairs:
            rows.append(
                Row(
                    (label,),
                    None,
                    note="No ligand contacts within 0.40 nm at step zero.",
                    details=details,
                )
            )
            continue
        series = tuple(
            sum(dist(frame[i], frame[j]) <= _CUTOFF_NM for i, j in pairs) / len(pairs)
            for frame in window.frames
        )
        rows.append(Row((label,), fmean(series), series, details=details))
    return rows
