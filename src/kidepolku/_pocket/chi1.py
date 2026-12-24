"""First side-chain torsion relative to run step zero."""

import math
import re

from . import Frame, Point, Row, Window

TITLE = "Side-chain χ1 shift"
UNIT = "deg"
METHOD = (
    "Each frame shows the absolute shortest angular difference in χ1 from run "
    "step zero (0 to 180 degrees). The phase mean requires a defined torsion "
    "in the reference and every frame. Only standard residues with χ1 are supported."
)

_GAMMA = {
    **dict.fromkeys("ARG ASN ASP GLN GLU HIS LEU LYS MET PHE PRO TRP TYR".split(), "CG"),
    "CYS": "SG",
    "ILE": "CG1",
    "SER": "OG",
    "THR": "OG1",
    "VAL": "CG1",
}


def _sub(a: Point, b: Point) -> Point:
    return a[0] - b[0], a[1] - b[1], a[2] - b[2]


def _cross(a: Point, b: Point) -> Point:
    x, y, z = a
    u, v, w = b
    return y * w - z * v, z * u - x * w, x * v - y * u


def _dot(a: Point, b: Point) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _angle(frame: Frame, indices: tuple[int, ...]) -> float | None:
    n, ca, cb, gamma = (frame[i] for i in indices)
    first, axis, last = _sub(ca, n), _sub(cb, ca), _sub(gamma, cb)
    left, right = _cross(first, axis), _cross(axis, last)
    length = math.hypot(*axis)
    # Reject zero bonds and numerically collinear triples before atan2.
    if math.hypot(*left) <= 1e-12 * length * math.hypot(*first) or math.hypot(
        *right
    ) <= 1e-12 * length * math.hypot(*last):
        return None
    sine = _dot(_cross(left, right), axis) / length
    return math.degrees(math.atan2(sine, _dot(left, right)))


def measure(window: Window) -> list[Row]:
    """Report mean absolute wrapped χ1 shifts and retain signed torsions."""
    rows = []
    for label, atoms in sorted(window.residues.items()):
        match = re.fullmatch(r"([A-Z]{3})-?[0-9]+", label.rpartition(":")[2])
        residue = match[1] if match else ""
        if residue not in _GAMMA:
            note = (
                f"{residue} has no χ1 torsion."
                if residue in {"ALA", "GLY"}
                else "Unsupported residue for χ1."
            )
            rows.append(Row((label,), None, note=note))
            continue
        names = ["N", "CA", "CB", _GAMMA[residue]]
        missing = [name for name in names if name not in atoms]
        if missing:
            rows.append(Row((label,), None, note=f"Missing χ1 atoms {', '.join(missing)}."))
            continue

        indices = tuple(atoms[name] for name in names)
        reference = _angle(window.reference, indices)
        angles = [_angle(frame, indices) for frame in window.frames]
        shifts = tuple(
            None
            if angle is None or reference is None
            else abs(math.remainder(angle - reference, 360.0))
            for angle in angles
        )
        value = None
        note = ""
        if reference is None:
            note = "Degenerate χ1 geometry at run step zero."
        elif None in angles:
            note = "Degenerate χ1 geometry in one or more phase frames."
        else:
            value = math.fsum(s for s in shifts if s is not None) / len(shifts)
        details = {"atom_names": names, "reference_deg": reference, "angles_deg": angles}
        rows.append(Row((label,), value, shifts, note, details))
    return rows
