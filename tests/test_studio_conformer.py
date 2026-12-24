"""Local conformer choice, mechanics, export and isolated calculation boundaries."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Iterator
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku.studio._science import Data
from kidepolku.studio._server import Session

# PubChem Compound 5405, reduced PUG REST property fixture (NCBI).
_TERF = "CC(C)(C)C1=CC=C(C=C1)C(CCCN2CCC(CC2)C(C3=CC=CC=C3)(C4=CC=CC=C4)O)O"


@pytest.fixture
def session(tmp_path: Path) -> Iterator[Session]:
    pytest.importorskip("rdkit")
    s = Session(tmp_path / "out", tmp_path / "cache", True)
    try:
        yield s
    finally:
        s.pool.shutdown()


def _source(session: Session, **changes: object) -> Data:
    row: Data = dict(
        CID=5405,
        Title="Terfenadine",
        SMILES=_TERF,
        Charge=0,
        MolecularFormula="C32H41NO2",
        InChIKey="GUGOEEXESWIERI-UHFFFAOYSA-N",
    )
    row.update(changes)
    index = json.dumps({"IdentifierList": {"CID": [5405]}}).encode()
    records = json.dumps({"PropertyTable": {"Properties": [row]}}).encode()
    session.offline = False
    with patch(
        "kidepolku.bio._cache._download", side_effect=[(index, None), (records, None)]
    ):
        hit = session.dispatch("search", dict(mode="exact", query="terfenadine", page=1))[
            "rows"
        ][0]
    session.offline = True
    return dict(key=hit["key"], cid=5405, seed=42)


def test_build_both_local_forms_and_read_back_sdf(session: Session) -> None:
    chem = pytest.importorskip("rdkit.Chem")
    data = _source(session)
    with pytest.raises(ValueError, match="stereochemistry"):
        session.dispatch("view", data)
    choices = session.dispatch("conformers", data)
    assert choices["atoms"] == 76
    assert {v["label"] for v in choices["variants"]} == {"9 R", "9 S"}
    hashes = set()
    for v in choices["variants"]:
        card = session.dispatch(
            "build-3d", dict(data, smiles=v["smiles"], action="minimize")
        )
        assert card["local"] and card["prepared"] and card["cid"] is None
        assert card["parent_cid"] == 5405 and card["formula"] == "C32H41NO2"
        g = session.dispatch("view", dict(key=card["key"]))
        assert len(g["points"]) == 76 and g["symbols"].count("H") == 41
        r = g["receipt"]
        hashes.add(g["sha256"])
        assert r["parent"]["smiles"] == _TERF and r["prepared_sha256"] == g["sha256"]
        assert (
            r["parent"]["records_sha256"]
            == session.records[data["key"]].page.records.sha256
        )
        assert r["mechanics"]["final_kj_mol"] < r["mechanics"]["initial_kj_mol"]
        assert hashlib.sha256(r["sdf"].encode()).hexdigest() == r["file_sha256"]
        model = chem.MolFromMolBlock(r["sdf"], removeHs=False)
        chem.RemoveStereochemistry(model)
        chem.AssignStereochemistryFrom3D(model)
        assert chem.MolToSmiles(chem.RemoveHs(model)) == v["smiles"]
        assert chem.FindMolChiralCenters(model, useLegacyImplementation=False) == [
            (8, v["label"][-1])
        ]
        for xyz, point in zip(
            model.GetConformer().GetPositions(), g["points"], strict=True
        ):
            assert xyz / 10 == pytest.approx(point, abs=5.1e-6)
    assert len(hashes) == 2 and not session.runs


def test_local_review_and_project_restore(session: Session) -> None:
    data = _source(session)
    form = session.dispatch("conformers", data)["variants"][0]
    request = dict(data, smiles=form["smiles"], action="embed")
    card = session.dispatch("build-3d", request)
    key = card["key"]
    g = session.dispatch("view", dict(key=key))
    assert not g["receipt"]["mechanics"]
    doc = session.dispatch("project-create", dict(name="Models"))
    saved = session.dispatch(
        "project-add",
        dict(
            id=doc["id"], revision=doc["revision"], key=key, geometry=g["sha256"], seed=None
        ),
    )
    restored = session.dispatch(
        "project-view",
        dict(id=doc["id"], revision=saved["revision"], item=saved["structures"][0]["id"]),
    )
    assert restored["prepared"] and restored["smiles"] == form["smiles"]
    view = session.dispatch("view", dict(key=restored["key"]))
    assert view == g
    args = dict(key=key, geometry=g["sha256"])
    for kind in ("point", "optimize"):
        options = session.dispatch("options", dict(args, task=kind))
        assert {o["engine"] for o in options["options"]} == {"XTB"}
        model = dict(kind=kind, engine="XTB", method="GFN2-xTB", basis=None)
        review = session.dispatch("review", dict(args, settings=model))
        assert review["geometry"]["sha256"] == g["sha256"]
        assert review["identity"] == g["receipt"]
        with pytest.raises(ValueError, match="Geometry mismatch"):
            session.dispatch("review", dict(args, settings=model, geometry="wrong"))
        with pytest.raises(ValueError, match="Above 64"):
            session.dispatch("review", dict(args, settings=dict(model, engine="PySCF")))
        with pytest.raises(ValueError, match="no verified CID"):
            session.dispatch("review", dict(args, settings=dict(model, kind="water")))
    edited = session.dispatch("edit", dict(args, atom=1, point_nm=list(g["points"][0])))
    assert "prepared" not in edited and "smiles" not in edited
    assert not session.runs


def test_energy_matches_independent_rdkit_evaluation(session: Session) -> None:
    chem = pytest.importorskip("rdkit.Chem")
    ff = pytest.importorskip("rdkit.Chem.rdForceFieldHelpers")
    data = dict(key="702", cid=702, seed=42)
    (form,) = session.dispatch("conformers", data)["variants"]
    request = dict(data, smiles=form["smiles"], action="energy")
    card = session.dispatch("build-3d", request)
    g = session.dispatch("view", dict(key=card["key"]))
    r = g["receipt"]
    m = chem.MolFromMolBlock(r["sdf"], removeHs=False)
    for i, p in enumerate(g["points"]):
        m.GetConformer().SetAtomPosition(i, tuple(x * 10 for x in p))
    mm = ff.MMFFGetMoleculeForceField(m, ff.MMFFGetMoleculeProperties(m))
    assert r["mechanics"]["final_kj_mol"] == pytest.approx(
        mm.CalcEnergy() * 4.184, abs=1e-8
    )
    assert r["mechanics"]["initial_kj_mol"] == r["mechanics"]["final_kj_mol"]
    repeat = session.dispatch("build-3d", request)
    assert session.dispatch("view", dict(key=repeat["key"])) == g
    with (
        patch.object(ff, "MMFFGetMoleculeProperties", return_value=None),
        pytest.raises(ValueError, match="parameters"),
    ):
        session.dispatch("build-3d", request)
    with (
        patch.object(ff, "MMFFGetMoleculeForceField") as field,
        pytest.raises(ValueError, match="converge"),
    ):
        field.return_value.Minimize.return_value = 1
        session.dispatch("build-3d", dict(request, action="minimize"))


@pytest.mark.parametrize(
    "changes",
    [
        dict(action="minimize"),
        dict(smiles="CCO", action="minimize"),
        dict(cid=702),
        dict(seed=True),
        dict(action="unknown", smiles="C"),
        dict(cid=None),
    ],
)
def test_no_implicit_or_swapped_choice(session: Session, changes: Data) -> None:
    source = _source(session)
    with pytest.raises(ValueError):
        session.dispatch(
            "build-3d" if "action" in changes else "conformers", dict(source, **changes)
        )
    assert not session.local and not session.runs


@pytest.mark.parametrize(
    ("changes", "error"),
    [
        (dict(Charge=1), "neutral"),
        (dict(MolecularFormula="C8H10N4O2"), "formula"),
        (dict(SMILES="CC.O"), "connected"),
        (dict(SMILES="CCCl"), "standard"),
        (
            dict(SMILES="CC(O)C(O)C(O)C(O)C", MolecularFormula="C6H14O4", InChIKey=None),
            "three unspecified",
        ),
        (dict(SMILES="C" * 32, MolecularFormula="C32H66", InChIKey=None), "96"),
        (dict(InChIKey="AAAAAAAAAAAAAA-BBBBBBBBBB-C"), "InChIKey"),
    ],
)
def test_parent_checks_precede_enumeration(
    session: Session, changes: Data, error: str
) -> None:
    source = _source(session, **changes)
    with pytest.raises(ValueError, match=error):
        session.dispatch("conformers", source)
    assert not session.local


def test_double_bond_choices_and_fixed_assignment(session: Session) -> None:
    source = _source(session, SMILES="CC=CC", MolecularFormula="C4H8", InChIKey=None)
    variants = session.dispatch("conformers", source)["variants"]
    assert {v["label"][-1] for v in variants} == {"E", "Z"}


def test_specified_stereo_retained(session: Session) -> None:
    source = _source(session, SMILES="C/C=C/C", MolecularFormula="C4H8", InChIKey=None)
    variants = session.dispatch("conformers", source)["variants"]
    assert len(variants) == 1 and variants[0]["label"].endswith("E")
    with pytest.raises(ValueError, match="listed"):
        session.dispatch("build-3d", dict(source, action="embed", smiles="C/C=C\\C"))
