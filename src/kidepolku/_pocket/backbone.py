"""Per-residue heavy backbone displacement in the protein frame."""

from math import dist, fsum, sqrt

from . import Row, Window

TITLE = "Backbone RMSD"
UNIT = "nm"
METHOD = (
    "Each frame shows the equally weighted RMSD of N, CA, C and O from run step zero "
    "after the global protein fit. The summary averages these frame RMSDs. "
    "Local rigid motion contributes because residues are not fitted separately."
)
_NAMES = ("N", "CA", "C", "O")


def measure(window: Window) -> list[Row]:
    """Return each residue's mean backbone RMSD and its per-frame values."""
    rows = []
    for label, atoms in sorted(window.residues.items()):
        indices = [atoms[name] for name in _NAMES if name in atoms]
        missing = [name for name in _NAMES if name not in atoms]
        duplicates = sorted({i for i in indices if indices.count(i) > 1})
        invalid = [i for i in indices if not 0 <= i < len(window.reference)]
        problems = []
        if missing:
            problems.append(f"Missing backbone atoms {', '.join(missing)}.")
        if duplicates:
            problems.append(f"Duplicate backbone indices {duplicates}.")
        if invalid:
            problems.append(f"Out-of-range backbone indices {invalid}.")
        if problems:
            rows.append(Row((label,), None, note=" ".join(problems)))
            continue

        series = tuple(
            sqrt(
                fsum(dist(frame[i], window.reference[i]) ** 2 for i in indices)
                / len(indices)
            )
            for frame in window.frames
        )
        rows.append(Row((label,), fsum(series) / len(series), series))
    return rows
