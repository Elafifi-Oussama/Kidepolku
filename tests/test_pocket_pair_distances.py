"""Known distances and rigid motion of pocket Cα pairs."""

from kidepolku._pocket import Frame, Window
from kidepolku._pocket.pair_distances import measure


def _window() -> Window:
    def frame(trp_x: float, gly_y: float, shift: float) -> Frame:
        return (
            (trp_x, 0.0, shift),
            (9.0, 9.0, 9.0),
            (0.0, 0.0, shift),
            (0.0, gly_y, shift),
            (1.0, 1.0, 1.0),
        )

    return Window(
        residues={"A:TRP40": {"CA": 0, "CB": 1}, "A:ASN99": {"CA": 2}, "B:GLY5": {"CA": 3}},
        ligand=(4,),
        serials=(1, 2, 3, 4, 5),
        reference=frame(6.0, 8.0, 0.0),
        frames=(frame(3.0, 4.0, 1.0), frame(3.0, 0.0, 2.0)),
        times_ps=(1.0, 2.0),
    )


def test_pair_population_deviation_excludes_reference() -> None:
    rows = measure(_window())
    assert [row.sites for row in rows] == [
        ("A:ASN99", "A:TRP40"),
        ("A:ASN99", "B:GLY5"),
        ("A:TRP40", "B:GLY5"),
    ]
    assert rows[2].series == (5.0, 3.0)
    assert rows[2].value == 1.0
    assert rows[2].details == {"reference_nm": 10.0, "mean_nm": 4.0}


def test_rigid_translation_and_coincident_sites() -> None:
    translated, coincident, _ = measure(_window())
    assert translated.series == (3.0, 3.0)
    assert translated.value == 0.0
    assert coincident.series == (4.0, 0.0)
    assert coincident.value == 2.0
