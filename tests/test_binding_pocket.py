"""Distance and identity controls for static PDB protein–ligand analysis."""

import base64
import gzip
import hashlib
import io
import json
from pathlib import Path
from typing import Any

import pytest

import kidepolku
from kidepolku import K, ProteinComplex, angstrom, nm
from kidepolku.bio import BioError
from kidepolku.studio._analysis import analyze
from kidepolku.studio._server import Session

SOURCE = Path(kidepolku.__file__).parent / "data" / "3MXF.pdb.gz"
PDB = gzip.decompress(SOURCE.read_bytes())
DIGEST = "534dcb8ea9fa29956249b5133b22187c3867363b16a6b98dd8219c18c5d3250f"


def _sample() -> bytes:
    # N to C1 = 3–4–5 Å exactly. Hydrogen, another copy of LIG and water are closer.
    lines = []
    for i, (tag, name, res, number, x, y, element) in enumerate(
        (
            ("ATOM", "N", "GLY", 4, 10, 20, "N"),
            ("ATOM", "CA", "GLY", 4, 9, 20, "C"),
            ("ATOM", "C", "GLY", 4, 8, 20, "C"),
            ("ATOM", "O", "GLY", 4, 7, 20, "O"),
            ("ATOM", "H", "GLY", 4, 11, 20, "H"),
            ("HETATM", "C1", "LIG", 7, 13, 24, "C"),
            ("HETATM", "O1", "LIG", 7, 14, 24, "O"),
            ("HETATM", "C1", "LIG", 8, 11, 21, "C"),
            ("HETATM", "O1", "LIG", 8, 12, 21, "O"),
            ("HETATM", "O", "HOH", 9, 10, 21, "O"),
        ),
        1,
    ):
        lines.append(
            f"{tag:<6}{i:5} {name:>4} {res} A{number:4}    {x:8.3f}{y:8.3f}{0:8.3f}{1:6.2f}{10:6.2f}          {element:>2}\n"
        )
    return ("".join(lines) + "CONECT    6    7    7\nCONECT    7    6\n").encode()


def test_explicit_ligand_and_inclusive_cutoff(tmp_path: Path) -> None:
    raw = _sample()
    assert ProteinComplex.options(raw) == ({"A:7": "LIG", "A:8": "LIG"}, ())
    path = tmp_path / "local.pdb"
    path.write_bytes(raw)
    model = ProteinComplex.open(path, ligand="A:7")
    assert model.ligand_links == ((6, 7),)
    assert model.excluded_sites == 4
    assert model.binding_pocket(within=0.499999 * nm).contacts == ()
    pocket = model.binding_pocket(within=5 * angstrom)
    assert pocket.residues == ("A:4",)
    (pair,) = pocket.contacts
    assert (pair.protein.serial, pair.ligand.serial) == (1, 6)
    assert pair.distance == 0.5 * nm
    assert pocket.provenance["source_sha256"] == hashlib.sha256(raw).hexdigest()
    assert pocket.provenance["within_nm"] == 0.5
    assert (
        ProteinComplex.open(path, ligand="A:8")
        .binding_pocket(within=0.5 * nm)
        .contacts[0]
        .ligand.serial
        == 8
    )
    assert path.read_bytes() == raw


@pytest.mark.parametrize("cutoff", [0, -1, 1.1])
def test_bad_cutoff(cutoff: float) -> None:
    with pytest.raises(ValueError, match="radius"):
        ProteinComplex.from_bytes(_sample(), ligand="A:7").binding_pocket(
            within=cutoff * nm
        )


def test_wrong_dimensions() -> None:
    with pytest.raises(ValueError, match="radius"):
        ProteinComplex.from_bytes(_sample(), ligand="A:7").binding_pocket(within=300 * K)


@pytest.mark.parametrize(
    ("old", "bad", "error"),
    [
        (b"HETATM    6", b"HETATM    1", "serial"),
        (b"GLY A   4", b"GLY B   4", "chain"),
        (b"ATOM      1", b"HETATM    1", "N, CA"),
        (b"1.00 10.00", b"0.00 10.00", "zero occupancy"),
        (b"           N\n", b"            \n", "element"),
        (b"  13.000  24.000", b"  10.000  20.000", "Coincident"),
        (b"  13.000  24.000", b"          24.000", "coordinate"),
        (b"CONECT    6", b"CONECT    X", "CONECT"),
    ],
)
def test_rejections(old: bytes, bad: bytes, error: str) -> None:
    assert old in _sample()
    with pytest.raises(BioError, match=error):
        ProteinComplex.from_bytes(_sample().replace(old, bad, 1), ligand="A:7")


@pytest.mark.parametrize("key", ["A:4", "A:9", "LIG", "A:20"])
def test_not_one_candidate(key: str) -> None:
    with pytest.raises(BioError, match="HETATM"):
        ProteinComplex.from_bytes(_sample(), ligand=key)


def test_explicit_conformers() -> None:
    assert ProteinComplex.options(PDB) == (
        {"A:1": "JQ1", "A:170": "EDO", "A:2": "EDO", "A:3": "EDO", "A:171": "DMS"},
        ("A", "B"),
    )
    for label in (None, "Z"):
        with pytest.raises(BioError, match="altloc"):
            ProteinComplex.from_bytes(PDB, ligand="A:1", altloc=label)
    with pytest.raises(BioError, match="altloc"):
        ProteinComplex.from_bytes(_sample(), ligand="A:7", altloc="A")
    second = ProteinComplex.from_bytes(PDB, ligand="A:1", altloc="B")
    assert second.protein != ProteinComplex.example().protein
    assert dict(second.alternates) == dict.fromkeys(("A:51", "A:72", "A:103", "A:127"), "B")


def test_brd4() -> None:
    model = ProteinComplex.example()
    assert model.source_sha256 == hashlib.sha256(PDB).hexdigest() == DIGEST
    assert (len(model.protein), len(model.ligand), len(model.ligand_links)) == (
        1059,
        31,
        34,
    )
    for radius, counts in (
        (0.3, (0, 0)),
        (0.35, (3, 2)),
        (0.4, (47, 10)),
        (0.45, (126, 14)),
        (0.6, (508, 19)),
    ):
        pocket = model.binding_pocket(within=radius * nm)
        assert (len(pocket.contacts), len(pocket.residues)) == counts
    nearest = model.binding_pocket(within=0.4 * nm).contacts[0]
    assert (nearest.protein.residue, nearest.protein.name, nearest.ligand.name) == (
        "A:140",
        "ND2",
        "NAP",
    )
    assert nearest.distance.value == pytest.approx(0.314852378108, abs=1e-12)


@pytest.mark.parametrize("label", ["A", "B"])
def test_independent_reader(label: str) -> None:
    mda = pytest.importorskip("MDAnalysis")
    u = mda.Universe(io.StringIO(PDB.decode("ascii")), format="PDB")
    protein = u.select_atoms(
        "protein and record_type ATOM and not altLoc " + ("B" if label == "A" else "A")
    )
    ligand = u.select_atoms("resname JQ1")
    d = mda.lib.distances.distance_array(protein.positions, ligand.positions) / 10
    model = ProteinComplex.from_bytes(PDB, ligand="A:1", altloc=label)
    for radius in (0.35, 0.4, 0.45, 0.6):
        expected = {
            (protein[i].id, ligand[j].id): d[i, j]
            for i, j in zip(*(d <= radius).nonzero(), strict=True)
        }
        pairs = model.binding_pocket(within=radius * nm).contacts
        observed = {(c.protein.serial, c.ligand.serial): c.distance.value for c in pairs}
        assert observed == pytest.approx(expected, abs=3e-7, rel=0)


def test_studio_pdb(tmp_path: Path) -> None:
    session = Session(tmp_path, None, True)
    request: dict[str, Any] = dict(
        source="pdb", metric="ligands", files=[base64.b64encode(PDB).decode()]
    )
    try:
        assert analyze(request)["labels"] == ("A", "B")
        request.update(metric="pocket")
        with pytest.raises(ValueError, match="required"):
            analyze(request)
        request.update(ligand="A:1", altloc="A")
        recorded = session.dispatch("analysis-pocket", {})
        assert recorded == analyze(request)
        assert len(recorded["contacts"]) == 508
        assert recorded["provenance"]["source_sha256"] == DIGEST
        assert "3MXF" in json.dumps(recorded, allow_nan=False)
        with pytest.raises(ValueError, match="required"):
            analyze(dict(request, path="secret.pdb"))
        with pytest.raises(ValueError, match="ligand options"):
            analyze(dict(request, metric="rmsd"))
    finally:
        session.pool.shutdown()
