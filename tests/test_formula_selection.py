"""Public formula queries and replay of the actual structure chooser payload."""

import ast
import html
import json
import re
import sys
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import Ligand
from kidepolku.bio import BioError
from kidepolku.bio._cache import _host
from kidepolku.bio._formula import molecular_formula
from kidepolku.cli import main

_DOWNLOAD = "kidepolku.bio._cache._download"
_ROWS = [
    dict(
        CID=962,
        Title="Water",
        IUPACName="oxidane",
        MolecularFormula="H2O",
        Charge=0,
        SMILES="O",
        InChIKey="XLYOFNOQVPJJNP-UHFFFAOYSA-N",
    ),
    dict(
        CID=24602,
        Title="Deuterium Oxide",
        MolecularFormula="H2O",
        Charge=0,
        SMILES="[2H]O[2H]",
    ),
    dict(CID=171528, MolecularFormula="H2O+", Charge=1, SMILES="[OH2+]"),
]


def replies(*rows: dict[str, object]) -> list[tuple[bytes, None]]:
    return [
        (
            json.dumps({"IdentifierList": {"CID": [row["CID"] for row in rows]}}).encode(),
            None,
        ),
        (json.dumps({"PropertyTable": {"Properties": rows}}).encode(), None),
    ]


@pytest.mark.parametrize(
    ("query", "normal"),
    [
        ("H₁₀C₈", "C8H10"),
        ("NaCl", "ClNa"),
        ("CO", "CO"),
        ("Co", "Co"),
        ("O1H2", "H2O"),
        ("H10C8O2N4", "C8H10N4O2"),
        ("Og", "Og"),
        ("Fe2O3", "Fe2O3"),
    ],
)
def test_formula_case_and_order(query: str, normal: str) -> None:
    assert molecular_formula(query) == normal


@pytest.mark.parametrize(
    "query",
    [
        "",
        "C0",
        "C02",
        "c6h6",
        "CH3CH2OH",
        "CH4?x",
        "Na+",
        "2H2O",
        "H2 O",
        "H2O/JSON",
        "C100000",
        "C₂.H₄",
        "(CH2)2",
        "Xx2",
        "C８H１０",
        "C8H10\n",
        False,
        123,
    ],
)
def test_invalid_formula_never_requests(query: str, tmp_path: Path) -> None:
    with patch(_DOWNLOAD) as call, pytest.raises(BioError, match="formula"):
        Ligand.search(formula=query, cache_dir=tmp_path)
    call.assert_not_called()


def test_formula_mode_is_explicit(tmp_path: Path) -> None:
    with patch(_DOWNLOAD) as call:
        with pytest.raises(BioError):
            Ligand.search()
        with pytest.raises(BioError):
            Ligand.search("water", formula="H2O")
        with pytest.raises(BioError):
            Ligand.search(formula="H2O", exact=True)
        call.assert_not_called()
    with patch(_DOWNLOAD, side_effect=replies(*_ROWS)):
        page = Ligand.search(formula="OH₂", cache_dir=tmp_path)
    assert page.index.url.endswith("/fastformula/H2O/cids/JSON")
    assert page.by_formula and "molecular formula" in page.describe()
    assert [r.cid for r in page.matches] == [962, 24602, 171528]
    assert page.choose(cid=171528).charge.value == 1
    assert Ligand.search(formula="H2O", cache_dir=tmp_path, offline=True) == page
    with pytest.raises(BioError, match="Offline"):
        Ligand.search("H2O", cache_dir=tmp_path, offline=True)
    with pytest.raises(BioError):
        replace(page, by_formula=False).choose(cid=962)
    for tail in ["?x=1", "#fragment", "/other"]:
        with pytest.raises(BioError):
            _host(page.index.url + tail)


def test_wrong_composition_not_cached(tmp_path: Path) -> None:
    with (
        patch(_DOWNLOAD, side_effect=replies(*_ROWS)),
        pytest.raises(BioError, match="mismatch"),
    ):
        Ligand.search(formula="H2O2", cache_dir=tmp_path)
    assert len(list(tmp_path.iterdir())) == 1


@pytest.mark.parametrize("mode", ["formula", "word", "complete"])
def test_choice_from_html_rechecks_cached_evidence(tmp_path: Path, mode: str) -> None:
    cache = tmp_path / "cache"
    with patch(_DOWNLOAD, side_effect=replies(*_ROWS)):
        page = (
            Ligand.search(formula="H2O", cache_dir=cache)
            if mode == "formula"
            else Ligand.search("water", exact=mode == "complete", cache_dir=cache)
        )
    sheet = page.save_html(tmp_path / "choices.html").read_text()
    assert "Save selection" in sheet and "Isotope label" in sheet
    templates = re.findall(r'<option data-example="([^"]+)"', sheet)
    assert len(templates) == 14
    assert "ORCA (experimental)" in sheet and "heat of formation" in sheet
    for engine in (
        "XTB",
        "CP2K",
        "PySCF",
        "NWChem",
        "OpenMM",
        "GROMACS",
        "ORCA",
        "Psi4",
        "DFTBPlus",
        "QuantumEspresso",
        "MOPAC",
        "TBLite",
    ):
        assert any(f"{engine}()" in template for template in templates)
    for template in templates:
        code = html.unescape(template).replace("CID_NUMBER", "962")
        assert "kidepolku-962.json" in code
        assert not any(
            isinstance(node, ast.Attribute) and node.attr in ("run", "simulate")
            for node in ast.walk(ast.parse(code))
        )
    assert sheet.count('data-example="yes"') == 1
    receipts = [
        json.loads(html.unescape(s)) for s in re.findall('data-record="([^"]+)"', sheet)
    ]
    assert [r["cid"] for r in receipts] == [962, 24602, 171528]
    file = tmp_path / "choice.json"
    with patch(_DOWNLOAD) as call:
        for record in receipts:
            file.write_text(json.dumps(record))
            ligand = Ligand.from_selection(file, cache_dir=cache)
            assert ligand == page.choose(cid=record["cid"])
            assert ligand.search_choice and ligand.search_choice.by_formula == (
                mode == "formula"
            )
        with pytest.raises(BioError, match="Offline"):
            Ligand.from_selection(file, cache_dir=tmp_path / "wrong")
        for field, bad in dict(
            cid=24602,
            query="H2O2",
            title="Other",
            charge=False,
            page=True,
            page_size=0,
            smiles="N",
            iupac="wrong",
            inchikey="changed",
            index_sha256="0" * 64,
            records_sha256="1" * 64,
            unknown="x",
            schema="old",
            mode="url",
        ).items():
            file.write_text(json.dumps({**receipts[0], field: bad}))
            with pytest.raises(BioError):
                Ligand.from_selection(file, cache_dir=cache)
        call.assert_not_called()


@pytest.mark.parametrize("raw", [b"[1]", b"{}", b"X" * 65537, b"no"])
def test_bad_file(raw: bytes, tmp_path: Path) -> None:
    path = tmp_path / "bad.json"
    path.write_bytes(raw)
    with pytest.raises(BioError):
        Ligand.from_selection(path, cache_dir=tmp_path)


def test_formula_cli(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    with (
        patch.object(
            sys,
            "argv",
            ["kidepolku", "search", "--formula", "H2O", "--cache-dir", str(tmp_path)],
        ),
        patch(_DOWNLOAD, side_effect=replies(*_ROWS)),
    ):
        assert main() == 0
    assert "CID 962" in capsys.readouterr().out
