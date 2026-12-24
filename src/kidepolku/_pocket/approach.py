"""Nearest heavy atoms between each pocket residue and the ligand."""

from math import dist, fsum

from . import Frame, Row, Window

TITLE = "Minimum ligand distance"
UNIT = "nm"
METHOD = (
    "Each frame gives the shortest direct heavy-atom distance from the residue "
    "to the ligand. The summary averages these minima over saved frames. "
    "Pairs list protein then ligand serials, with ties resolved by lowest local "
    "indices in that order. No periodic images are considered."
)


def closest(
    frame: Frame, protein: tuple[int, ...], ligand: tuple[int, ...]
) -> tuple[float, int, int]:
    """Return minimum distance and the local protein and ligand indices."""
    return min((dist(frame[i], frame[j]), i, j) for i in protein for j in ligand)


def measure(window: Window) -> list[Row]:
    """Average each residue's nearest ligand distance over the saved frames."""
    rows = []
    serials = window.serials
    for label, atoms in sorted(window.residues.items()):
        protein = tuple(atoms.values())
        reference, ref_i, ref_j = closest(window.reference, protein, window.ligand)
        matches = [closest(frame, protein, window.ligand) for frame in window.frames]
        series = tuple(distance for distance, _, _ in matches)
        rows.append(
            Row(
                sites=(label,),
                value=fsum(series) / len(series),
                series=series,
                details={
                    "reference_minimum_nm": reference,
                    "reference_pair_serials": [serials[ref_i], serials[ref_j]],
                    "frame_pair_serials": [[serials[i], serials[j]] for _, i, j in matches],
                },
            )
        )
    return rows
