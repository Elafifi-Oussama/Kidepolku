"""Known backbone displacements from a distinct step-zero reference."""

from kidepolku._pocket import Frame, Window
from kidepolku._pocket.backbone import measure


def _window() -> Window:
    def frame(t: float) -> Frame:
        return (
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (1.0, 1.0, 0.0),
            (1.0, 1.0, 2.0 * t),
            (0.0, 99.0 * t, 0.0),
            *((x + 3.0 * t, 4.0 * t, 1.0) for x in range(4)),
            (12.0, 1.0, 0.0),
        )

    return Window(
        residues={
            "A:GLY2": {"N": 5, "CA": 6, "C": 7, "O": 8},
            "A:ALA1": {"CB": 4, "O": 3, "N": 0, "C": 2, "CA": 1},
        },
        ligand=(9,),
        serials=tuple(range(1, 11)),
        reference=frame(0.0),
        frames=(frame(1.0), frame(3.0)),
        times_ps=(1.0, 3.0),
    )


def test_mean_of_frame_rmsds_retains_rigid_translation() -> None:
    ala, gly = measure(_window())
    assert (ala.sites, gly.sites) == (("A:ALA1",), ("A:GLY2",))
    # Only O moves in the Ala backbone, so RMSD is half its displacement.
    assert ala.series == (1.0, 3.0)
    assert ala.value == 2.0
    assert gly.series == (5.0, 15.0)
    assert gly.value == 10.0


def test_incomplete_or_aliased_backbone_is_undefined() -> None:
    window = _window()
    del window.residues["A:ALA1"]["O"]
    window.residues["A:ALA1"]["OXT"] = 3
    window.residues["A:GLY2"]["C"] = 6
    ala, gly = measure(window)
    assert ala.value is None and not ala.series
    assert "Missing backbone atoms O" in ala.note
    assert gly.value is None and not gly.series
    assert "Duplicate backbone indices [6]" in gly.note


def test_negative_index_does_not_select_ligand() -> None:
    window = _window()
    window.residues["A:ALA1"]["N"] = -1
    ala, gly = measure(window)
    assert ala.value is None and "Out-of-range backbone indices [-1]" in ala.note
    assert gly.value == 10.0
