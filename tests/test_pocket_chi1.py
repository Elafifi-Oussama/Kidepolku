"""Signed χ1 geometry and shortest angular shifts."""

import json
import math
from dataclasses import replace

import pytest

from kidepolku._pocket import Frame, Window
from kidepolku._pocket.chi1 import measure


def _frame(angle: float) -> Frame:
    # Looking along CA to CB, rotate from the N direction around positive z.
    theta = math.radians(angle)
    return (
        (1.0, 0.0, -0.5),
        (0.0, 0.0, 0.0),
        (0.0, 0.0, 1.0),
        (math.cos(theta), math.sin(theta), 1.5),
        (0.0, -1.0, 1.0),
        (3.0, 0.0, 0.0),
        (5.0, 0.0, 0.0),
    )


def _window(residue: str = "TRP", gamma: str = "CG") -> Window:
    return Window(
        residues={
            "B:GLY2": {"CA": 5},
            f"A:{residue}40": {"N": 0, "CA": 1, "CB": 2, gamma: 3, "CG2": 4},
        },
        ligand=(6,),
        serials=tuple(range(1, 8)),
        reference=_frame(179.0),
        frames=(_frame(-179.0), _frame(90.0)),
        times_ps=(1.0, 2.0),
    )


@pytest.mark.parametrize(
    ("residue", "gamma"),
    [
        ("TRP", "CG"),
        ("VAL", "CG1"),
        ("ILE", "CG1"),
        ("CYS", "SG"),
        ("SER", "OG"),
        ("THR", "OG1"),
    ],
)
def test_signed_angles_and_wraparound(residue: str, gamma: str) -> None:
    row, gly = measure(_window(residue, gamma))
    assert row.sites == (f"A:{residue}40",)
    assert row.details["atom_names"] == ["N", "CA", "CB", gamma]
    assert row.details["reference_deg"] == pytest.approx(179)
    assert row.details["angles_deg"] == pytest.approx([-179, 90])
    assert row.series == pytest.approx((2, 89))
    assert row.value == pytest.approx(45.5)
    assert gly.value is None and "no χ1" in gly.note


@pytest.mark.parametrize(
    ("residue", "reason"), [("VAL", "CG1"), ("ALA", "no χ1"), ("UNK", "Unsupported")]
)
def test_no_fallback_to_another_atom(residue: str, reason: str) -> None:
    row, _ = measure(_window(residue))
    assert row.value is None and not row.series
    assert reason in row.note


@pytest.mark.parametrize("index", [0, 2, 3])
def test_undefined_frame_invalidates_mean(index: int) -> None:
    window = _window()
    bad = list(window.frames[0])
    bad[index] = (0.0, 0.0, 0.0)
    row, _ = measure(replace(window, frames=(tuple(bad), window.frames[1])))
    assert row.value is None and "Degenerate" in row.note
    assert len(row.series) == 2 and row.series[0] is None
    assert row.series[1] == pytest.approx(89)
    assert row.details["angles_deg"] == [None, pytest.approx(90)]
    json.dumps(row.details, allow_nan=False)


def test_undefined_reference_prevents_all_shifts() -> None:
    window = _window()
    bad = list(window.reference)
    bad[3] = (0.0, 0.0, 2.0)
    row, _ = measure(replace(window, reference=tuple(bad)))
    assert row.value is None and "step zero" in row.note
    assert row.series == (None, None)
    assert row.details["reference_deg"] is None
    assert row.details["angles_deg"] == pytest.approx([-179, 90])
