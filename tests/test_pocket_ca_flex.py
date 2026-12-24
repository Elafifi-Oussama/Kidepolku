from math import sqrt

from kidepolku._pocket import Frame, Row, Window
from kidepolku._pocket.ca_flex import measure


def _window(frames: tuple[Frame, ...]) -> Window:
    return Window(
        residues={"A:TRP40": {"CA": 0, "CB": 1}, "A:ASN99": {"CA": 2}},
        ligand=(3,),
        serials=(1, 2, 3, 4),
        reference=((9.0, 9.0, 9.0),) * 4,
        frames=frames,
        times_ps=tuple(float(i) for i in range(len(frames))),
    )


def test_population_rmsf_about_phase_mean() -> None:
    fixed = (0.1, 0.2, 0.3)
    frames: tuple[Frame, ...] = (
        ((1.0, 2.0, 3.0), fixed, fixed, fixed),
        ((2.0, 4.0, 5.0), (5.0, 0.0, 0.0), fixed, fixed),
        ((3.0, 6.0, 7.0), fixed, fixed, fixed),
    )
    assert measure(_window(frames)) == [
        Row(("A:ASN99",), 0.0, (0.0, 0.0, 0.0)),
        Row(("A:TRP40",), sqrt(6.0), (3.0, 0.0, 3.0)),
    ]


def test_rigid_constant_coordinates_give_exact_zero() -> None:
    frame: Frame = (
        (0.1, 0.2, 0.3),
        (0.4, 0.5, 0.6),
        (0.7, 0.8, 0.9),
        (1.0, 1.1, 1.2),
    )
    assert measure(_window((frame,) * 3)) == [
        Row((label,), 0.0, (0.0,) * 3) for label in ("A:ASN99", "A:TRP40")
    ]
