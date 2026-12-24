"""Known displacements of aligned side-chain heavy atoms."""

import math

import pytest

from kidepolku._pocket import Frame, Window
from kidepolku._pocket.sidechain import measure


def _window(oxygen: str = "O", terminal: str = "OXT") -> Window:
    def frame(t: float) -> Frame:
        shift = 3.0 if t == 2 else 0.0
        return (
            (t, 0.0, 0.0),
            (0.0, 4.0 + shift, 6.0 + shift),
            (2.0, 1.0, 7.0),
            *((i + t * 10, 0.0, 0.0) for i in range(8)),
        )

    return Window(
        residues={
            "A:SER3": {"CB": 0, "OG": 1, "CA": 3},
            "A:GLY2": {"N": 4, "CA": 5, "C": 6, oxygen: 7, terminal: 8},
            "A:ALA1": {"CB": 2, "CA": 9},
        },
        ligand=(10,),
        serials=tuple(range(1, 12)),
        reference=frame(99.0),
        frames=(frame(0.0), frame(1.0), frame(2.0)),
        times_ps=(0.0, 1.0, 2.0),
    )


def test_sidechain_rmsf() -> None:
    ala, gly, ser = measure(_window())
    assert (ala.sites, gly.sites, ser.sites) == (("A:ALA1",), ("A:GLY2",), ("A:SER3",))
    assert ala.value == 0.0
    assert ala.series == (0.0, 0.0, 0.0)
    # Squared distances to each site's own mean are (1, 0, 1) and (2, 2, 8).
    assert ser.value == pytest.approx(math.sqrt(14 / 6))
    assert ser.series == pytest.approx((math.sqrt(1.5), 1.0, math.sqrt(4.5)))
    assert ser.details["atom_names"] == ["CB", "OG"]


@pytest.mark.parametrize(
    ("oxygen", "terminal"),
    [
        ("O", "OXT"),
        ("OT1", "OT2"),
        ("O1", "O2"),
        ("OC1", "OC2"),
        ("OCT1", "OCT2"),
        ("O", "OT"),
    ],
)
def test_backbone_only_is_undefined(oxygen: str, terminal: str) -> None:
    _, gly, _ = measure(_window(oxygen, terminal))
    assert gly.value is None
    assert gly.note and not gly.series
