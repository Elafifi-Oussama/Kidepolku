"""Per-residue Cα fluctuations in a globally aligned phase."""

from math import dist, fsum, sqrt

from . import Row, Window

TITLE = "Cα RMSF"
UNIT = "nm"
METHOD = (
    "Each frame shows the distance from each Cα to its mean position in this phase. "
    "RMSF is the square root of the sum of squared distances divided by the frame count. "
    "Only the global protein fit is applied, so pocket motion contributes."
)


def measure(window: Window) -> list[Row]:
    """Return population RMSF and individual distances to each phase mean."""
    rows = []
    count = len(window.frames)
    for label, atoms in sorted(window.residues.items()):
        points = [frame[atoms["CA"]] for frame in window.frames]
        # Sum offsets so a stationary atom keeps its exact coordinates.
        center = tuple(
            base + fsum(point[axis] - base for point in points) / count
            for axis, base in enumerate(points[0])
        )
        series = tuple(dist(point, center) for point in points)
        rmsf = sqrt(fsum(distance**2 for distance in series) / count)
        rows.append(Row(sites=(label,), value=rmsf, series=series))
    return rows
