"""Analytic checks for the geometric pocket radius of gyration."""

import pytest

from kidepolku._pocket import Frame, Window
from kidepolku._pocket.compactness import measure

_TRIANGLE: Frame = ((0.0, 0.0, 0.0), (3.0, 0.0, 0.0), (0.0, 3.0, 0.0))


def _window(first: Frame, second: Frame) -> Window:
    # These side-chain and ligand positions must not affect the radius.
    extras: Frame = ((9.0, 9.0, 9.0), (-7.0, -7.0, -7.0))
    return Window(
        residues={"A:TRP40": {"CA": 0, "CB": 3}, "A:ASN99": {"CA": 1}, "B:GLY5": {"CA": 2}},
        ligand=(4,),
        serials=(1, 2, 3, 4, 5),
        reference=_TRIANGLE + extras,
        frames=(first + extras, second + extras),
        times_ps=(1.0, 2.0),
    )


def test_translation_and_rotation_preserve_radius() -> None:
    # The reference centroid is (1, 1, 0), with squared distances 2, 5 and 5.
    shifted = tuple((x + 7, y - 2, z + 4) for x, y, z in _TRIANGLE)
    rotated = tuple((x, -z, y) for x, y, z in _TRIANGLE)
    (row,) = measure(_window(shifted, rotated))
    assert row.sites == ()
    assert row.series == pytest.approx((2.0, 2.0))
    assert row.value == pytest.approx(2.0)


def test_expansion_averages_phase_radii_only() -> None:
    doubled = tuple((2 * x, 2 * y, 2 * z) for x, y, z in _TRIANGLE)
    (row,) = measure(_window(_TRIANGLE, doubled))
    assert row.series == pytest.approx((2.0, 4.0))
    assert row.value == pytest.approx(3.0)
    assert row.details["reference_nm"] == pytest.approx(2.0)


def test_coincident_sites_have_zero_radius() -> None:
    collapsed = ((0.1, 0.1, 0.1),) * 3
    (row,) = measure(_window(collapsed, collapsed))
    assert row.series == (0.0, 0.0)
    assert row.value == 0.0
    assert row.details["reference_nm"] == pytest.approx(2.0)
