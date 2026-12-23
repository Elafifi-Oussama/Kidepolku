"""Original 2D drawing of C[C@H](O)CC with all ten hydrogens mapped."""

import hashlib
from pathlib import Path

import pytest

from kidepolku import e
from kidepolku.bio import Ligand

SDF = Path(__file__).parent / "fixtures" / "ligand" / "butanol.sdf"


def test_review() -> None:
    pytest.importorskip("rdkit")
    graph = Ligand.review_sdf(SDF)
    assert graph.formula == "C4H10O" and graph.charge == 0 * e
    assert graph.elements == tuple("CCOCC" + "H" * 10)
    assert graph.atom_maps == tuple(range(1, 16))
    assert graph.stereo == ((2, "S"),)
    assert graph.provenance["sdf_sha256"] == hashlib.sha256(SDF.read_bytes()).hexdigest()
    assert graph.bonds == tuple(
        (a, b, 1)
        for a, b in [
            (1, 2),
            (2, 3),
            (2, 4),
            (4, 5),
            (1, 6),
            (1, 7),
            (1, 8),
            (2, 9),
            (3, 10),
            (4, 11),
            (4, 12),
            (5, 13),
            (5, 14),
            (5, 15),
        ]
    )


@pytest.mark.parametrize(
    ("old", "new", "message"),
    [
        ("  2  9  1  6", "  2  9  1  0", "stereochemistry"),
        ("  2  9  1  6", "  2  9  1  1", "butan"),
        (" 15  0  0\n", " 14  0  0\n", "atom maps"),
        (" 15  0  0\n", "  0  0  0\n", "atom maps"),
        ("  1  2  1  0", "  1  2  2  0", "sanitization"),
        ("$$$$", "$$$$\n$$$$", "one complete"),
    ],
)
def test_bad_graph(tmp_path: Path, old: str, new: str, message: str) -> None:
    pytest.importorskip("rdkit")
    changed = tmp_path / "changed.sdf"
    changed.write_text(SDF.read_text().replace(old, new))
    with pytest.raises(ValueError, match=message):
        Ligand.review_sdf(changed)
