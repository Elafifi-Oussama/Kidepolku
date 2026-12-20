"""Public record identities, metadata and scientific caveats with synthetic responses."""

import hashlib
import json
from datetime import datetime
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import e
from kidepolku.bio import BioError, Ligand, UniProt

DOWNLOAD = "kidepolku.bio._cache._download"
ENTRY = {
    "primaryAccession": "P0CG48",
    "uniProtkbId": "UBC_HUMAN",
    "proteinDescription": {"recommendedName": {"fullName": {"value": "Polyubiquitin-C"}}},
    "sequence": {"value": "MQIF", "length": 4},
    "uniProtKBCrossReferences": [
        {"database": "PDB", "id": "1UBQ"},
        {"database": "Other", "id": "data"},
        {"database": "PDB", "id": "1UBQ"},
    ],
}
COMPOUND = {
    "CID": 2519,
    "MolecularFormula": "C8H10N4O2",
    "Charge": 0,
    "ConformerCount3D": 1,
}


def properties(*records: dict[str, object]) -> bytes:
    return json.dumps({"PropertyTable": {"Properties": records}}).encode()


def test_uniprot_metadata_and_offline_default_cache(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path))
    payload = json.dumps(ENTRY).encode()
    with patch(DOWNLOAD, return_value=(payload, "2026_04")) as transport:
        record = UniProt.fetch("p0cg48")
        assert UniProt.fetch("P0CG48") == UniProt.fetch("P0CG48", offline=True) == record
        transport.assert_called_once_with("https://rest.uniprot.org/uniprotkb/P0CG48.json")
    assert record.accession == "P0CG48" and record.name == "Polyubiquitin-C"
    assert record.sequence == "MQIF" and record.pdb_ids == ("1UBQ",)
    (asset,) = record.assets
    assert asset.path.is_relative_to(tmp_path / "kidepolku" / "bio")
    assert asset.data == asset.path.read_bytes() == payload
    assert asset.sha256 == hashlib.sha256(payload).hexdigest()
    assert datetime.fromisoformat(asset.fetched_at).tzinfo is not None
    assert asset.source == "UniProtKB" and asset.version == "2026_04"
    assert "P0CG48" in asset.citation and "CC BY" in asset.citation
    meta = json.loads(asset.path.with_name("metadata.json").read_text())
    for field in ("sha256", "url", "source", "fetched_at", "version", "citation"):
        assert meta[field] == getattr(asset, field)


def test_ten_character_accession_and_name_fallback(tmp_path: Path) -> None:
    entry = dict(
        ENTRY,
        primaryAccession="A0A123B456",
        proteinDescription={},
        uniProtKBCrossReferences=[],
    )
    with patch(DOWNLOAD, return_value=(json.dumps(entry).encode(), None)):
        record = UniProt.fetch("A0A123B456", cache_dir=tmp_path)
        assert record.name == "UBC_HUMAN" and record.pdb_ids == ()


@pytest.mark.parametrize(
    "change",
    [
        {"primaryAccession": "Q12345"},
        {"sequence": None},
        {"sequence": {"value": "AA", "length": 1}},
        {"sequence": {"value": "A!", "length": 2}},
        {"uniProtKBCrossReferences": {}},
        {"uniProtKBCrossReferences": [{"database": "PDB", "id": "../x"}]},
    ],
)
def test_bad_uniprot_response_is_not_cached(
    change: dict[str, object], tmp_path: Path
) -> None:
    with patch(DOWNLOAD, return_value=(json.dumps({**ENTRY, **change}).encode(), None)):
        with pytest.raises(BioError, match="UniProt"):
            UniProt.fetch("P0CG48", cache_dir=tmp_path)
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize(
    "identifier", ["P0CG48-1", "P0CG48?foo", "../P0CG48", "P0CG48\n", "A1234"]
)
def test_accession_before_network(identifier: str, tmp_path: Path) -> None:
    with patch(DOWNLOAD) as transport, pytest.raises(BioError, match="accession"):
        UniProt.fetch(identifier, cache_dir=tmp_path)
    transport.assert_not_called()


def test_pubchem_name_and_cid(tmp_path: Path) -> None:
    with patch(DOWNLOAD, return_value=(properties(COMPOUND), None)) as transport:
        by_name = Ligand.from_pubchem("Caffeine", cache_dir=tmp_path)
        assert Ligand.from_pubchem("caffeine", cache_dir=tmp_path, offline=True) == by_name
        by_id = Ligand.from_pubchem(2519, cache_dir=tmp_path)
    assert transport.call_count == 2
    assert "/name/caffeine/" in by_name.assets[0].url
    assert "/cid/2519/" in by_id.assets[0].url
    assert by_id.cid == by_name.cid == 2519
    assert by_id.formula == "C8H10N4O2" and by_id.charge == 0 * e
    assert by_id.has_3d is True and by_id.smiles is None
    assert by_id.assets[0].version is None and by_id.warnings


@pytest.mark.parametrize(("extra", "state"), [({}, None), ({"ConformerCount3D": 0}, False)])
def test_unknown_is_distinct_from_zero(
    extra: dict[str, int], state: bool | None, tmp_path: Path
) -> None:
    item = {"CID": 123, "Charge": -1, "MolecularFormula": "Cl-", "SMILES": "[Cl-]", **extra}
    with patch(DOWNLOAD, return_value=(properties(item), None)):
        ion = Ligand.from_pubchem("test ion", cache_dir=tmp_path)
    assert ion.has_3d is state and ion.charge == -1 * e and ion.smiles == "[Cl-]"
    assert "/name/test%20ion/" in ion.assets[0].url


@pytest.mark.parametrize(
    "bad",
    [
        "",
        " ",
        "12",
        True,
        0,
        -1,
        10**10,
        "../a",
        "a%2fb",
        "https://x",
        "water?cid",
        "x\r\n",
        "x" * 81,
    ],
)
def test_compound_before_network(bad: str | int, tmp_path: Path) -> None:
    with patch(DOWNLOAD) as transport, pytest.raises(BioError, match="CID"):
        Ligand.from_pubchem(bad, cache_dir=tmp_path)
    transport.assert_not_called()


@pytest.mark.parametrize(
    "bad",
    [
        b"<html>not a result</html>",
        b"[]",
        properties(),
        properties(COMPOUND, COMPOUND),
        properties({**COMPOUND, "CID": 99}),
        properties({**COMPOUND, "Charge": True}),
        properties({**COMPOUND, "ConformerCount3D": -1}),
        properties({**COMPOUND, "MolecularFormula": ""}),
    ],
)
def test_failed_parse_can_be_retried(bad: bytes, tmp_path: Path) -> None:
    with patch(DOWNLOAD, side_effect=[(bad, None), (properties(COMPOUND), None)]):
        with pytest.raises(BioError, match="PubChem"):
            Ligand.from_pubchem(2519, cache_dir=tmp_path)
        assert not list(tmp_path.iterdir())
        assert Ligand.from_pubchem(2519, cache_dir=tmp_path).cid == 2519
