"""Consecutive sampled heavy-atom contacts with the ligand."""

from math import dist

from . import Row, Window

TITLE = "Longest ligand contact run"
UNIT = "frames"
_CUTOFF_NM = 0.40
METHOD = (
    f"Any residue and ligand heavy atoms within {_CUTOFF_NM:.2f} nm inclusive "
    "count as contact, using direct distances without periodic images. "
    "The timeline counts consecutive saved frames in contact, resetting to zero "
    "on a miss. The summary is the longest run. Episode indices are zero-based "
    "and inclusive. Spans between first and last samples cannot establish contact "
    "lifetimes or continuity between frames."
)


def measure(window: Window) -> list[Row]:
    """Track contact runs independently for each residue within this window."""
    rows = []
    last = len(window.frames) - 1
    for label, atoms in sorted(window.residues.items()):
        series = []
        episodes = []
        streak = 0
        for index, frame in enumerate(window.frames):
            contact = any(
                dist(frame[i], frame[j]) <= _CUTOFF_NM
                for i in atoms.values()
                for j in window.ligand
            )
            if contact:
                streak += 1
            if streak and (not contact or index == last):
                end = index if contact else index - 1
                start = end - streak + 1
                episodes.append(
                    {
                        "start_index": start,
                        "end_index": end,
                        "frames": streak,
                        "span_ps": window.times_ps[end] - window.times_ps[start],
                        "left_boundary": start == 0,
                        "right_boundary": end == last,
                    }
                )
            if not contact:
                streak = 0
            series.append(streak)
        rows.append(
            Row(
                sites=(label,),
                value=max(series),
                series=tuple(series),
                details={"cutoff_nm": _CUTOFF_NM, "episodes": episodes},
            )
        )
    return rows
