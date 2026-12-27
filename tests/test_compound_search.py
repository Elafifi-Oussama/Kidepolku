"""Offline PubChem pages with three chemically distinct xylene records."""

import json
import sys
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import Ligand, e
from kidepolku.bio import BioError
from kidepolku.bio._cache import _host
from kidepolku.bio.search import _receipt, compound
from kidepolku.cli import main

_DOWNLOAD = "kidepolku.bio._cache._download"
_XYLENES = [
    dict(
        CID=7237,
        Title="O-Xylene",
        IUPACName="1,2-xylene",
        SMILES="CC1=CC=CC=C1C",
        InChIKey="CTQNGGLPUBDAKN-UHFFFAOYSA-N",
    ),
    dict(
        CID=7929,
        Title="M-Xylene",
        IUPACName="1,3-xylene",
        SMILES="CC1=CC(=CC=C1)C",
        InChIKey="IVSZLXZYQVIEFR-UHFFFAOYSA-N",
    ),
    dict(
        CID=7809,
        Title="P-Xylene",
        IUPACName="1,4-xylene",
        SMILES="CC1=CC=C(C=C1)C",
        InChIKey="URLKBWYHVLBVBO-UHFFFAOYSA-N",
    ),
]
_ROWS = [dict(x, MolecularFormula="C8H10", Charge=0) for x in _XYLENES]


def index(*cids: object) -> tuple[bytes, None]:
    return json.dumps({"IdentifierList": {"CID": cids}}).encode(), None


def records(*rows: object) -> tuple[bytes, None]:
    return json.dumps({"PropertyTable": {"Properties": rows}}).encode(), None


def test_isomers_and_pagination(tmp_path: Path) -> None:
    replies = [index(7237, 7929, 7809), records(_ROWS[1], _ROWS[0]), records(_ROWS[2])]
    with patch(_DOWNLOAD, side_effect=replies) as transport:
        page = Ligand.search("xylene", page_size=2, cache_dir=tmp_path)
        assert page.total == 3 and page.pages == 2
        assert [x.iupac_name for x in page.matches] == ["1,2-xylene", "1,3-xylene"]
        assert all(x.formula == "C8H10" and x.charge == 0 * e for x in page.matches)
        for cid in [True, 1, 7809]:
            with pytest.raises(BioError, match="displayed"):
                page.choose(cid=cid)
        other = Ligand.search("xylene", page_size=2, page=2, cache_dir=tmp_path)
        assert other.choose(cid=7809).smiles == _ROWS[2]["SMILES"]
        with pytest.raises(BioError, match="outside"):
            Ligand.search("xylene", page_size=2, page=3, cache_dir=tmp_path)
        assert transport.call_count == 3
        assert transport.call_args_list[1].args[0] == page.records.url
        assert "/cid/7237,7929/" in page.records.url
        assert (
            Ligand.search("xylene", page_size=2, cache_dir=tmp_path, offline=True) == page
        )
        page.records.path.write_bytes(b"{}")
        with pytest.raises(BioError, match="cache"):
            Ligand.search("xylene", page_size=2, cache_dir=tmp_path, offline=True)


def test_select_preserves_graph_and_receipts(tmp_path: Path) -> None:
    pytest.importorskip("rdkit")
    with patch(_DOWNLOAD, side_effect=[index(7237, 7929, 7809), records(*_ROWS)]):
        page = Ligand.search("xylene", cache_dir=tmp_path)
    fingerprints = set()
    for hit in page.matches:
        chosen = page.choose(cid=hit.cid)
        study = chosen.quantum(
            confirm_cid=hit.cid, seed=42, method="GFN2-xTB", charge=0, multiplicity=1
        )
        assert study.pubchem and study.pubchem.search_choice
        assert study.pubchem.search_choice.index_sha256 == page.index.sha256
        assert study.pubchem.record_sha256 == page.records.sha256
        assert study.pubchem.search_choice.inchikey == hit.inchikey
        assert len(study.molecule.atoms) == 18
        fingerprints.add(study.fingerprint)
    assert len(fingerprints) == 3
    with pytest.raises(BioError, match="Changed"):
        replace(page, matches=page.matches[::-1]).choose(cid=7237)
    for altered in [
        replace(chosen, smiles=page.matches[0].smiles),
        replace(chosen, assets=(page.records, replace(page.index, data=b"{}"))),
        replace(chosen, assets=(page.records,)),
    ]:
        with pytest.raises(BioError):
            altered.quantum(
                confirm_cid=7809, seed=42, method="GFN2-xTB", charge=0, multiplicity=1
            )


def test_reject_swapped_isomer_key(tmp_path: Path) -> None:
    pytest.importorskip("rdkit")
    swapped = dict(_ROWS[0], InChIKey=_ROWS[2]["InChIKey"])
    with patch(_DOWNLOAD, side_effect=[index(7237), records(swapped)]):
        ligand = Ligand.search("xylene", cache_dir=tmp_path).choose(cid=7237)
    with pytest.raises(BioError, match="InChIKey"):
        ligand.quantum(
            confirm_cid=7237, seed=42, method="GFN2-xTB", charge=0, multiplicity=1
        )


def test_display_optional_names_mixture_and_cli(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    first = dict(CID=4, MolecularFormula="C8H12O", Charge=0, SMILES="CC1=CC=C(C=C1)C.O")
    with patch(_DOWNLOAD, side_effect=[index(4, 7809), records(first, _ROWS[2])]):
        page = Ligand.search("p-xylene", cache_dir=tmp_path)
    assert page.matches[0].cid == 7809
    assert "multiple components" in str(page) and "IUPAC  unavailable" in str(page)
    with patch.object(
        sys,
        "argv",
        [
            "kidepolku",
            "search",
            "p-xylene",
            "--offline",
            "--cache-dir",
            str(tmp_path),
            "--details",
        ],
    ):
        assert main() == 0
    out = capsys.readouterr().out
    assert page.matches[0].url in out and "1,4-xylene" in out and "SMILES" in out
    with patch.object(
        sys,
        "argv",
        ["kidepolku", "search", "other", "--offline", "--cache-dir", str(tmp_path)],
    ):
        assert main() == 2 and "Offline" in capsys.readouterr().err


@pytest.mark.parametrize(
    "name", ["", "x/y", "x&cid=1", "x?x", "123", "x\n", " x", "a" * 101]
)
def test_bad_names(name: str, tmp_path: Path) -> None:
    with patch(_DOWNLOAD) as download, pytest.raises(BioError):
        Ligand.search(name, cache_dir=tmp_path)
    download.assert_not_called()


@pytest.mark.parametrize("page,size", [(0, 1), (True, 1), (1, False), (1, 26)])
def test_bad_pages(page: int, size: int, tmp_path: Path) -> None:
    with patch(_DOWNLOAD) as download, pytest.raises(BioError):
        Ligand.search("xylene", page=page, page_size=size, cache_dir=tmp_path)
    download.assert_not_called()


@pytest.mark.parametrize("ids", [index(), index(7237, 7237), index(True), index(-1)])
def test_invalid_index(ids: tuple[bytes, None], tmp_path: Path) -> None:
    with patch(_DOWNLOAD, return_value=ids), pytest.raises(BioError):
        Ligand.search("xylene", cache_dir=tmp_path)
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize(
    "bad",
    [
        records(),
        records(_ROWS[0], _ROWS[0]),
        records(_ROWS[0], _ROWS[2]),
        records(_ROWS[0], dict(_ROWS[1], Title="bad\nname")),
        records(_ROWS[0], dict(_ROWS[1], InChIKey="invalid")),
    ],
)
def test_incomplete_or_corrupt_page(bad: tuple[bytes, None], tmp_path: Path) -> None:
    with patch(_DOWNLOAD, side_effect=[index(7237, 7929), bad]), pytest.raises(BioError):
        Ligand.search("xylene", cache_dir=tmp_path)
    assert len(list(tmp_path.iterdir())) == 1


def test_strict_query_scope(tmp_path: Path) -> None:
    with patch(_DOWNLOAD, side_effect=[index(7237), records(_ROWS[0])]):
        page = Ligand.search("1,2-xylene", cache_dir=tmp_path)
    assert "1%2C2-xylene" in page.index.url
    for url in (
        page.index.url + "&url=evil",
        page.records.url + "?name_type=word",
        page.index.url + "#frag",
        page.index.url.replace("word", "other"),
    ):
        with pytest.raises(BioError):
            _host(url)


def test_complete_names_use_separate_index(tmp_path: Path) -> None:
    with patch(_DOWNLOAD, side_effect=[index(7237), records(_ROWS[0])]):
        page = Ligand.search("o-xylene", exact=True, cache_dir=tmp_path)
    assert page.index.url.endswith("?name_type=complete")
    assert page.choose(cid=7237).search_choice is not None
    with pytest.raises(BioError, match="Offline"):
        Ligand.search("o-xylene", cache_dir=tmp_path, offline=True)
    with pytest.raises(BioError, match="Changed"):
        replace(page, exact=False).choose(cid=7237)


def test_safe_offline_structure_sheet(tmp_path: Path) -> None:
    pytest.importorskip("rdkit")
    unsafe = dict(_ROWS[0], Title="<script>alter()</script>")
    with patch(_DOWNLOAD, side_effect=[index(7237), records(unsafe)]):
        page = Ligand.search("xylene", cache_dir=tmp_path)
    target = page.save_html(tmp_path / "isomer.html")
    html = target.read_text()
    assert "data:image/svg+xml;base64," in html
    assert "<script>alter()" not in html and "&lt;script&gt;" in html
    assert page.records.sha256 in html and "choose(cid=7237)" in html
    with pytest.raises(FileExistsError):
        page.save_html(target)
    with pytest.raises(BioError):
        page.save_html(tmp_path / "wrong.txt")


def test_inchikey_has_its_own_exact_route(tmp_path: Path) -> None:
    live = Path(__file__).parent / "fixtures/compounds/pubchem-2026-12-27.json"
    aspirin = json.loads(live.read_bytes())["PropertyTable"]["Properties"][0]
    key = "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"
    with patch(_DOWNLOAD, side_effect=[index(2244), records(aspirin)]) as transport:
        page = Ligand.search(key, cache_dir=tmp_path)
        url = transport.call_args_list[0].args[0]
        assert url.endswith(f"/rest/pug/compound/inchikey/{key}/cids/JSON")
        assert _host(url) == "pubchem.ncbi.nlm.nih.gov"
        assert page.mode == "InChIKey" and page.matches[0].title == "Aspirin"
        # A saved selection finds the same page again.
        note = tmp_path / "choice.json"
        note.write_text(json.dumps(_receipt(page, page.matches[0])), encoding="utf-8")
        assert Ligand.from_selection(note, cache_dir=tmp_path).cid == 2244
        assert transport.call_count == 2


def test_inchikey_never_returns_another_compound(tmp_path: Path) -> None:
    replies = [index(7237), records(_ROWS[0])]
    with patch(_DOWNLOAD, side_effect=replies), pytest.raises(BioError, match="InChIKey"):
        Ligand.search("BSYNRYMUTXBXSQ-UHFFFAOYSA-N", cache_dir=tmp_path)


def test_one_compound_by_its_cid(tmp_path: Path) -> None:
    with patch(_DOWNLOAD, side_effect=[records(_ROWS[0])]) as transport:
        hit, asset = compound(7237, cache_dir=tmp_path)
        assert hit.title == "O-Xylene" and hit.smiles == _ROWS[0]["SMILES"]
        assert asset.url.endswith("/InChIKey/JSON") or "InChIKey" in asset.url
        assert compound(7237, cache_dir=tmp_path, offline=True)[0] == hit
        assert transport.call_count == 1
    with patch(_DOWNLOAD, side_effect=[records(_ROWS[1])]), pytest.raises(BioError):
        compound(7809, cache_dir=tmp_path)
    for wrong in (0, True, -1):
        with pytest.raises(BioError, match="CID"):
            compound(wrong, cache_dir=tmp_path)
