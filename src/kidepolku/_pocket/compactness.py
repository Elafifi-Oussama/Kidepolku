"""Geometric radius of gyration of the selected pocket Cα sites."""

from math import dist, sqrt
from statistics import fmean

from . import Frame, Row, Window

TITLE = "Pocket Cα radius of gyration"
UNIT = "nm"
METHOD = (
    "Each frame shows the root mean square distance of all selected pocket Cα sites "
    "from their centroid, with equal weight per site. The summary averages these "
    "radii over the phase. This measures Cα spread and cannot determine pocket volume."
)


def measure(window: Window) -> list[Row]:
    """Return one pocket radius timeline with the step-zero radius for comparison."""
    indices = tuple(atoms["CA"] for atoms in window.residues.values())

    def radius(frame: Frame) -> float:
        points = [frame[i] for i in indices]
        centroid = tuple(
            base + fmean(point[axis] - base for point in points)
            for axis, base in enumerate(points[0])
        )
        return sqrt(fmean(dist(point, centroid) ** 2 for point in points))

    series = tuple(radius(frame) for frame in window.frames)
    return [
        Row(
            sites=(),
            value=fmean(series),
            series=series,
            details={"reference_nm": radius(window.reference)},
        )
    ]
