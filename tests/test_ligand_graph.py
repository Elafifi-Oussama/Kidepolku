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


def test_seeded_geometry(tmp_path: Path) -> None:
    pytest.importorskip("rdkit")
    import importlib
    import json

    np = importlib.import_module("numpy")
    graph = Ligand.review_sdf(SDF)
    result = graph.conformer(seed=42, directory=tmp_path / "a")
    other = graph.conformer(seed=42, directory=tmp_path / "b")
    assert result.sdf_sha256 == other.sdf_sha256 and result.positions == other.positions
    raw = (result.directory / "conformer.sdf").read_bytes()
    info = json.loads((result.directory / "provenance.json").read_text())
    assert (
        info["seed"] == 42
        and info["sha256"]["conformer.sdf"] == hashlib.sha256(raw).hexdigest()
    )
    assert info["graph"]["sdf_sha256"] == graph.source_sha256
    coords = np.array([[v.value for v in xyz] for xyz in result.positions])
    assert coords.shape == (15, 3)
    # CIP priorities O, ethyl, methyl, H. The oriented determinant must be positive for S.
    sign = float(np.linalg.det(coords[[2, 3, 0]] - coords[8]))
    print(sign, result.positions[0])
    assert sign > 0
    assert float(raw.splitlines()[4][:10]) / 10 == pytest.approx(coords[0, 0], abs=1e-14)
    assert 0.12 < np.linalg.norm(coords[0] - coords[1]) < 0.18


def test_embedding_failure(tmp_path: Path) -> None:
    pytest.importorskip("rdkit")
    from unittest.mock import patch

    graph = Ligand.review_sdf(SDF)
    with (
        patch("rdkit.Chem.rdDistGeom.EmbedMolecule", return_value=-1),
        pytest.raises(ValueError, match="embedding failed"),
    ):
        graph.conformer(seed=1, directory=tmp_path)
    with pytest.raises(ValueError, match="seed"):
        graph.conformer(seed=-1, directory=tmp_path)
    assert not list(tmp_path.iterdir())


def test_mirrored_sdf(tmp_path: Path) -> None:
    chem = pytest.importorskip("rdkit.Chem")
    from kidepolku.bio._graph import _check_geometry, parse

    graph = Ligand.review_sdf(SDF)
    result = graph.conformer(seed=42, directory=tmp_path)
    mol = parse((result.directory / "conformer.sdf").read_bytes())
    conf = mol.GetConformer()
    for i, (x, y, z) in enumerate(conf.GetPositions()):
        conf.SetAtomPosition(i, (-x, y, z))
    with pytest.raises(ValueError, match="stereochemistry"):
        _check_geometry(graph, (chem.MolToMolBlock(mol) + "$$$$\n").encode())
