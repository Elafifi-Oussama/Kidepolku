"""Correlation of synthetic motions with known directions and amplitudes."""

import pytest

from kidepolku._pocket import Frame, Window
from kidepolku._pocket.correlation import measure


def _window(frames: tuple[Frame, ...]) -> Window:
    return Window(
        residues={"A:TRP40": {"CA": 0, "CB": 1}, "A:ASN99": {"CA": 2}, "B:GLY5": {"CA": 3}},
        ligand=(4,),
        serials=(1, 2, 3, 4, 5),
        reference=((9.0, 9.0, 9.0),) * 5,
        frames=frames,
        times_ps=tuple(float(i) for i in range(len(frames))),
    )


def test_parallel_and_opposite_motion_about_separate_phase_means() -> None:
    frames: tuple[Frame, ...] = tuple(
        (
            (x, 7.0, -x),
            (0.0, x, 0.0),
            (2 * x, 4.0, 3.0 - 2 * x),
            (-x, 0.0, x),
            (0.0, 0.0, 0.0),
        )
        for x in (1.0, 5.0, 6.0)
    )
    rows = measure(_window(frames))
    assert [row.sites for row in rows] == [
        ("A:ASN99", "A:TRP40"),
        ("A:ASN99", "B:GLY5"),
        ("A:TRP40", "B:GLY5"),
    ]
    assert [row.value for row in rows] == pytest.approx([1.0, -1.0, -1.0])
    assert all(row.series == () for row in rows)


def test_normalization_uses_all_frames_together() -> None:
    fixed = (0.0, 0.0, 0.0)
    frames: tuple[Frame, ...] = tuple(
        ((x, 0.0, 0.0), fixed, (y, 1.0, 0.0), (2.0 - y, 2.0, 0.0), fixed)
        for x, y in ((0.0, 0.0), (1.0, 2.0), (2.0, 1.0))
    )
    values = [row.value for row in measure(_window(frames))]
    assert values == pytest.approx([0.5, -1.0, -0.5])


def test_perpendicular_motion_and_stationary_decimal_coordinates() -> None:
    fixed = (0.1, 0.2, 0.3)
    frames: tuple[Frame, ...] = tuple(
        ((x, 1.0, 2.0), fixed, (2.0, -x, 4.0), fixed, fixed) for x in (1.0, 4.0, 7.0)
    )
    perpendicular, first, second = measure(_window(frames))
    assert perpendicular.value == 0.0
    for row in (first, second, *measure(_window(((fixed,) * 5,) * 3))):
        assert row.value is None
        assert "stationary" in row.note
        assert row.series == ()
