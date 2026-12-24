from kidepolku._pocket import Frame, Window
from kidepolku._pocket.approach import closest, measure


def test_minima_follow_changing_pairs_and_exclude_reference() -> None:
    protein: Frame = ((0, 0, 0), (0, 0, 4), (0, 0, 12))
    window = Window(
        residues={"B:GLY3": {"CA": 2}, "A:ALA1": {"CB": 1, "CA": 0}},
        ligand=(3, 4),
        serials=(17, 25, 82, 103, 105),
        reference=(*protein, (0, 0, 7), (0, 0, 10)),
        frames=(
            (*protein, (0, 0, 11), (0, 0, 1)),
            (*protein, (0, 0, 6), (0, 0, 9)),
        ),
        times_ps=(5.0, 10.0),
    )

    alanine, glycine = measure(window)
    assert alanine.sites == ("A:ALA1",)
    assert alanine.series == (1, 2)
    assert alanine.value == 1.5
    assert alanine.details == {
        "reference_minimum_nm": 3,
        "reference_pair_serials": [25, 103],
        "frame_pair_serials": [[17, 105], [25, 103]],
    }
    assert glycine.sites == ("B:GLY3",)
    assert glycine.series == (1, 3)
    assert glycine.value == 2
    assert glycine.details["frame_pair_serials"] == [[82, 103], [82, 105]]


def test_closest_breaks_ties_by_indices_even_in_reverse_order() -> None:
    frame: Frame = ((1, 2, 2), (-1, 2, 2), (0, 0, 0), (0, 4, 4))
    assert closest(frame, (1, 0), (3, 2)) == (3, 0, 2)


def test_coincident_atoms_have_zero_distance() -> None:
    frame: Frame = ((1, 2, 3), (2, 3, 4), (1, 2, 3))
    assert closest(frame, (1, 0), (2,)) == (0, 0, 2)
