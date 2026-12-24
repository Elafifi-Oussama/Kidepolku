"""Ligand identity, explicit proton choices, SDF checks and Studio review boundaries."""

import io
import json
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest

from kidepolku import LigandPreparation, Molecule, e
from kidepolku.bio._graph import chemistry
from kidepolku.bio._pubchem import embed_graph
from kidepolku.ligand_preparation import _verified_sdf
from kidepolku.studio import example
from kidepolku.studio._server import Session

pytest.importorskip("rdkit")


@pytest.mark.parametrize(
    ("name", "formula", "n", "charge"),
    [
        ("carboxylic acid", "C9H8O4", 21, 0),
        ("carboxylate", "C9H7O4-", 20, -1),
    ],
)
def test_aspirin_readback(
    tmp_path: Path, name: str, formula: str, n: int, charge: int
) -> None:
    chem = chemistry()
    ligand = example(2244)
    plan = LigandPreparation.from_pubchem(ligand, confirm_cid=2244)
    with patch("kidepolku.bio._cache._download") as fetch:
        model = plan.prepare(form=name, reviewed=True)
        assert plan.prepare(form=name, reviewed=True).sdf == model.sdf
        fetch.assert_not_called()
    assert model.formula == formula and model.charge == charge * e
    assert plan.review["site"] == 13 and plan.review["heavy_atoms"] == 13
    assert plan.forms[name]["delta_h"] == charge
    assert plan.forms[name]["supplied"] is (charge == 0)
    folder = model.save(tmp_path / "out")
    raw = (folder / "ligand.sdf").read_bytes()
    receipt = json.loads((folder / "preparation.json").read_bytes())
    assert receipt["output_sha256"] == sha256(raw).hexdigest()
    assert (
        receipt["review"]["source"]["record_sha256"]
        == sha256(ligand.assets[0].data).hexdigest()
    )
    assert receipt["review"]["source"]["cid"] == 2244
    assert receipt["review"]["seed"] == 42 and receipt["converged"]
    assert sum(receipt["formal_charges_e"]) == charge
    (mol,) = chem.ForwardSDMolSupplier(io.BytesIO(raw), removeHs=False)
    assert mol.GetNumAtoms() == n and mol.GetNumHeavyAtoms() == 13
    assert chem.GetFormalCharge(mol) == charge
    assert mol.GetAtomWithIdx(12).GetFormalCharge() == charge
    assert [a.GetSymbol() for a in mol.GetAtoms()][:13] == list("CCOOCCCCCCCOO")
    assert all(a.GetNumImplicitHs() == 0 for a in mol.GetAtoms())
    assert mol.GetBondBetweenAtoms(1, 2).GetBondTypeAsDouble() == 2
    assert sum(b.GetIsAromatic() for b in mol.GetBonds()) == 6
    if not charge:
        assert len(Molecule.from_file(folder / "ligand.sdf").atoms) == n
    with pytest.raises(FileExistsError):
        model.save(folder)


@pytest.mark.parametrize("start", ["CCN", "CC[NH3+]"])
def test_both_amine_directions(start: str) -> None:
    plan = LigandPreparation.from_smiles(start)
    assert set(plan.forms) == {"amine", "ammonium"}
    assert plan.forms["amine"]["supplied"] is (start == "CCN")
    for name, q, h in [("amine", 0, 7), ("ammonium", 1, 8)]:
        out = plan.prepare(form=name, reviewed=True)
        assert out.charge == q * e and out.provenance["atoms"] == h + 3
        assert out.provenance["formal_charges_e"][2] == q


@pytest.mark.parametrize(
    "smiles",
    ["NCC(=O)O", "[NH3+]CC(=O)[O-]", "CC(=O)N", "Nc1ccccc1", "O=C(O)CC(=O)O", "CCO"],
)
def test_no_speculative_forms(smiles: str) -> None:
    plan = LigandPreparation.from_smiles(smiles)
    assert list(plan.forms) == ["as supplied"]
    assert plan.review["site"] is None
    with pytest.raises(ValueError, match="one reviewed form"):
        plan.prepare(form="amine", reviewed=True)


@pytest.mark.parametrize(
    "smiles", ["C[C@H](O)C(=O)[O-]", "C[C@@H](O)C(=O)O", "C/C=C/C", "C/C=C\\C"]
)
def test_specific_stereo(smiles: str) -> None:
    chem = chemistry()
    plan = LigandPreparation.from_smiles(smiles)
    for name in plan.forms:
        result = plan.prepare(form=name, reviewed=True)
        mol = chem.MolFromMolBlock(result.sdf.decode())
        expected = chem.MolToSmiles(
            chem.MolFromSmiles(
                smiles.replace("[O-]", "O")
                if name == "carboxylic acid"
                else smiles.replace("(=O)O", "(=O)[O-]")
                if name == "carboxylate"
                else smiles
            )
        )
        assert chem.MolToSmiles(mol) == expected


@pytest.mark.parametrize(
    "bad",
    [
        "CC(O)C(=O)O",
        "CC=CC",
        "CC.[Na+]",
        "[13CH3]C",
        "C[CH2]",
        "O",
        "[H]C",
        "CCN name",
        "[CH3:1]C",
        "[NH3+]CC[NH3+]",
        "C" * 21,
        "C1CC",
        "",
    ],
)
def test_refuse_ambiguous_or_unsupported(bad: str) -> None:
    with pytest.raises(ValueError):
        LigandPreparation.from_smiles(bad)


def test_review_does_not_authorize_new_graph_or_seed() -> None:
    ligand = example(2244)
    with pytest.raises(ValueError, match="CID"):
        LigandPreparation.from_pubchem(ligand, confirm_cid=2519)
    with pytest.raises(ValueError):
        LigandPreparation.from_pubchem(replace(ligand, smiles="CCO"), confirm_cid=2244)
    plan = LigandPreparation.from_smiles("CCN")
    plan.forms.clear()
    assert len(plan.forms) == 2
    with pytest.raises(ValueError, match="Review"):
        plan.prepare(form="amine", reviewed=False)
    with pytest.raises(ValueError, match="Review"):
        replace(plan, _seed=2).prepare(form="amine", reviewed=True)
    with pytest.raises(ValueError, match="seed"):
        LigandPreparation.from_smiles("CCN", seed=True)


@pytest.mark.parametrize(
    ("function", "code", "error"),
    [
        ("rdDistGeom.EmbedMolecule", -1, "ETKDG"),
        ("rdForceFieldHelpers.MMFFHasAllMoleculeParams", False, "parameters"),
        ("rdForceFieldHelpers.MMFFOptimizeMolecule", 1, "converge"),
    ],
)
def test_failures_no_substitution(function: str, code: int, error: str) -> None:
    plan = LigandPreparation.from_smiles("CCO")
    with (
        patch("rdkit.Chem." + function, return_value=code),
        pytest.raises(ValueError, match=error),
    ):
        plan.prepare(form="as supplied", reviewed=True)


@pytest.mark.parametrize("damage", ["mirror", "break", "overlap"])
def test_damaged_coordinates(damage: str) -> None:
    chem = chemistry()
    graph = chem.MolFromSmiles("CC[C@H](C)O")
    full = embed_graph(graph, 42)
    conf = full.GetConformer()
    if damage == "mirror":
        for i, (x, y, z) in enumerate(conf.GetPositions()):
            conf.SetAtomPosition(i, (-x, y, z))
    elif damage == "break":
        conf.SetAtomPosition(0, (22.0, 0.0, 0.0))
    else:
        conf.SetAtomPosition(0, conf.GetAtomPosition(1))
    with pytest.raises(ValueError, match="stereochemistry|connectivity|overlapping"):
        _verified_sdf(full, graph)


def test_studio_identity_and_review(tmp_path: Path) -> None:
    s = Session(tmp_path, None, True)
    try:
        sources: list[tuple[dict[str, Any], str]] = [
            (dict(key="2244", cid=2244), "carboxylate"),
            (dict(smiles="CCN"), "ammonium"),
        ]
        for record, form in sources:
            request = dict(**record, seed=42, action="review")
            data = s.dispatch("prepare-ligand", request)
            assert data["images"][form].startswith("data:image/svg+xml;base64,")
            build = {
                **request,
                "action": "build",
                "reviewed": True,
                "form": form,
                "review_id": data["review_id"],
            }
            changes: list[dict[str, Any]] = [
                dict(seed=7),
                dict(reviewed=False),
                dict(review_id="old"),
                dict(key="unknown"),
                dict(extra=3),
                dict(form="unreviewed"),
                dict(smiles="CCO"),
                dict(cid=2519),
            ]
            for changed in changes:
                with pytest.raises(ValueError):
                    s.dispatch("prepare-ligand", {**build, **changed})
            result = s.dispatch("prepare-ligand", build)
            assert result["provenance"]["form"] == form
            assert (
                result["provenance"]["output_sha256"]
                == sha256(result["sdf"].encode()).hexdigest()
            )
            geo = result["geometry"]
            for line, point in zip(
                result["sdf"].splitlines()[4 : 4 + len(geo["points"])],
                geo["points"],
                strict=True,
            ):
                assert [float(x) / 10 for x in line.split()[:3]] == pytest.approx(
                    point, abs=1e-12
                )
    finally:
        s.pool.shutdown()
