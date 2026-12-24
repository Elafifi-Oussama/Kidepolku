from math import inf, nextafter

from kidepolku._pocket import Frame, Window
from kidepolku._pocket.episodes import measure


def _window(*distances: float) -> Window:
    def frame(distance: float) -> Frame:
        return (
            (0.0, 0.0, 2.0),
            (0.0, distance, 0.0),
            (0.0, 0.0, 3.0),
            (1.0, 0.0, 0.0),
            (0.0, 0.0, 0.0),
        )

    return Window(
        residues={"B:GLY2": {"CA": 2}, "A:ALA1": {"CA": 0, "CB": 1}},
        ligand=(3, 4),
        serials=(1, 2, 3, 4, 5),
        reference=frame(0.3),
        frames=tuple(frame(d) for d in distances),
        times_ps=tuple(25.0 + 2.5 * i for i in range(len(distances))),
    )


def test_inclusive_cutoff_gaps_and_window_edges() -> None:
    outside = nextafter(0.4, inf)
    ala, gly = measure(_window(0.4, 0.3, 0.4, outside, 0.4, 0.6, 0.3, 0.4))
    assert ala.sites == ("A:ALA1",)
    assert ala.series == (1, 2, 3, 0, 1, 0, 1, 2)
    assert ala.value == 3
    assert ala.details["cutoff_nm"] == 0.4
    assert ala.details["episodes"] == [
        {
            "start_index": 0,
            "end_index": 2,
            "frames": 3,
            "span_ps": 5.0,
            "left_boundary": True,
            "right_boundary": False,
        },
        {
            "start_index": 4,
            "end_index": 4,
            "frames": 1,
            "span_ps": 0.0,
            "left_boundary": False,
            "right_boundary": False,
        },
        {
            "start_index": 6,
            "end_index": 7,
            "frames": 2,
            "span_ps": 2.5,
            "left_boundary": False,
            "right_boundary": True,
        },
    ]
    assert gly.sites == ("B:GLY2",)
    assert gly.value == 0
    assert gly.series == (0,) * 8
    assert gly.details["episodes"] == []


def test_full_window_excludes_reference() -> None:
    ala, _ = measure(_window(0.3, 0.3))
    assert ala.series == (1, 2)
    assert ala.value == 2
    (episode,) = ala.details["episodes"]
    assert episode["left_boundary"] and episode["right_boundary"]
    assert episode["span_ps"] == 2.5


def test_last_frame_miss_closes_previous_run() -> None:
    ala, _ = measure(_window(0.7, 0.4, 0.7))
    assert ala.series == (0, 1, 0)
    (episode,) = ala.details["episodes"]
    assert episode["end_index"] == 1
    assert not episode["right_boundary"]
