"""Small synthetic coordinate files, atom order, record selection and edit handoff."""

import base64
import hashlib
import json
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import Molecule, nm
from kidepolku.studio._geometry import Data, import_file
from kidepolku.studio._server import Session

MOL = b"""Water
  Kidepolku         3D

  3  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    0.9680    0.0010    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.2120    0.9480    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  1  3  1  0
M  END
"""
SDF = (
    MOL
    + b"> <private>\nproperty value\n\n$$$$\n"
    + MOL.replace(b".9680", b".9720")
    + b"$$$$\n"
)
PDB = b"""HETATM    1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O
HETATM    2  H1  HOH A   1       0.968   0.001   0.000  1.00  0.00           H
HETATM    3  H2  HOH A   1      -0.212   0.948   0.000  1.00  0.00           H
CONECT    1    2    3
END
"""


def upload(kind: str, data: bytes) -> Data:
    return dict(format=kind, content=base64.b64encode(data).decode())


@pytest.mark.parametrize(
    ("kind", "content"), [("pdb", PDB), ("sdf", MOL + b"$$$$\n"), ("mol", MOL)]
)
def test_formats_agree(tmp_path: Path, kind: str, content: bytes) -> None:
    pytest.importorskip("rdkit")
    path = tmp_path / ("input." + kind)
    path.write_bytes(content)
    molecule = Molecule.from_file(path)
    local = import_file(upload(kind, content))
    assert local.molecule == molecule
    assert molecule.source_sha256 == hashlib.sha256(content).hexdigest()
    assert local.preview()["symbols"] == ["O", "H", "H"]
    assert local.preview()["bonds"] == [[1, 2], [1, 3]]
    assert local.preview()["points"] == [
        (0.0, 0.0, 0.0),
        (0.0968, 0.0001, 0.0),
        (-0.0212, 0.0948, 0.0),
    ]
    assert local.receipt["unit"] == "angstrom"
    with pytest.raises(ValueError, match="angstrom"):
        Molecule.from_file(path, unit=nm)
    with pytest.raises(ValueError, match="unit"):
        import_file(dict(upload(kind, content), unit="nm"))


def test_sdf_record_number_and_edited_handoff(tmp_path: Path) -> None:
    pytest.importorskip("rdkit")
    p = tmp_path / "multi.sdf"
    p.write_bytes(SDF)
    for record in (0, -1, None, 3, True):
        with pytest.raises(ValueError, match="record"):
            Molecule.from_file(p, record=record)
    first = Molecule.from_file(p, record=1)
    second = Molecule.from_file(p, record=2)
    assert first.atoms[1].coordinates_nm()[0] == 0.0968
    assert second.atoms[1].coordinates_nm()[0] == 0.0972
    session = Session(tmp_path, None, True)
    try:
        with patch("kidepolku.studio._server.lookup") as network:
            card = session.dispatch("import", dict(upload("sdf", SDF), record=2))
            assert card["record"] == 2 and card["cid"] is None
            initial = session.dispatch("view", card)
            change = session.dispatch(
                "edit",
                dict(
                    key=card["key"],
                    geometry=initial["sha256"],
                    atom=2,
                    point_nm=[0.11, 0.0, 0.0],
                ),
            )
            edited = session.dispatch("view", change)
            assert edited["bonds"] == initial["bonds"]
            assert edited["receipt"]["bond_orders"] == [1.0, 1.0]
            settings = dict(kind="point", engine="Psi4", method="RHF", basis="STO-3G")
            plan = session.dispatch(
                "review",
                dict(key=change["key"], geometry=edited["sha256"], settings=settings),
            )
            assert plan["identity"]["file_sha256"] == hashlib.sha256(SDF).hexdigest()
            assert plan["identity"]["record"] == 2
            assert plan["identity"]["edits"][0]["before_nm"] == (0.0972, 0.0001, 0.0)
            assert "property value" not in json.dumps(plan)
            assert plan["geometry"]["points"][1] == (0.11, 0.0, 0.0)
            assert "Psi4()" in plan["code"]
            network.assert_not_called()
    finally:
        session.pool.shutdown()


@pytest.mark.parametrize(
    "content",
    [
        MOL.replace(b"3D", b"2D"),
        MOL.replace(b"V2000", b"V3000"),
        MOL.replace(b"0.9680", b"      "),
        MOL.replace(b"0.9680", b"   nan"),
        MOL.replace(b"M  END", b"M  ISO  1   2   2\nM  END"),
        MOL.replace(b"M  END", b"M  CHG  1   1  -1\nM  END"),
        MOL + MOL,
        SDF,
    ],
)
def test_bad_mol(content: bytes) -> None:
    pytest.importorskip("rdkit")
    with pytest.raises(ValueError):
        import_file(upload("mol", content))


def test_no_implicit_hydrogen_embedding() -> None:
    chem = pytest.importorskip("rdkit.Chem")
    block = chem.MolToMolBlock(chem.MolFromSmiles("CC")).replace("2D", "3D")
    with pytest.raises(ValueError, match="hydrogen"):
        import_file(upload("mol", block.encode()))


@pytest.mark.parametrize(
    "content",
    [
        PDB.replace(b"    2  H1", b"    3  H1"),
        PDB.replace(b" 1.00", b" 0.50"),
        PDB.replace(b"           O", b"            "),
        PDB.replace(b"  H1  HOH", b"  H1 AHOH"),
        PDB.replace(b"HOH A   1", b"HOH A   2", 1),
        PDB.replace(b"    2    3", b"    2   42"),
        PDB.replace(b"0.968", b"     "),
        PDB + PDB,
    ],
)
def test_reject_ambiguous_pdb(content: bytes) -> None:
    with pytest.raises(ValueError):
        import_file(upload("pdb", content))


def test_preserve_serial_order_and_no_path(tmp_path: Path) -> None:
    raw = PDB.replace(b"    1  O", b"   27  O").replace(b"CONECT    1", b"CONECT   27")
    local = import_file(upload("pdb", raw))
    assert local.receipt["site_ids"][0] == dict(serial=27, name="O")
    for args in (
        dict(path=str(tmp_path), format="pdb"),
        upload("arbitrary", raw),
        upload("mol", b"X" * 16385),
        upload("sdf", MOL),
    ):
        with pytest.raises(ValueError):
            import_file(args)
