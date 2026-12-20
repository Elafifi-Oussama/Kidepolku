"""Small synthetic legacy PDB records. All HTTP responses are supplied offline."""

import hashlib
import json
from pathlib import Path

import pytest

from kidepolku import angstrom
from kidepolku.bio import _cache
from kidepolku.bio._common import BioError
from kidepolku.bio.protein import Protein

RCSB = "https://files.rcsb.org/download/1UBQ.pdb"
API = "https://alphafold.ebi.ac.uk/api/prediction/P0CG48"
MODEL = "https://alphafold.ebi.ac.uk/files/AF-P0CG48-F1-model_v6.pdb"
ATOM = "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 90.00           C"
OTHER = "ATOM      2  CA  GLY A   2       2.000   3.000   4.000  1.00 60.00           C"
HEADER = f"{'HEADER':62}1UBQ\nREVDAT   3   13-FEB-24 1UBQ    1       REMARK\n"
EXPERIMENT = (
    HEADER
    + "REMARK   2 RESOLUTION.    1.80 ANGSTROMS.\n"
    + "REMARK 465   M RES C SSSEQI\nREMARK 465     VAL B     3A\n"
    + f"{ATOM}\n{OTHER.replace('GLY A', 'GLY B')}\nEND   \n"
)
PREDICTION = (
    "HEADER\nDBREF  XXXX A    1     2  UNP    P0CG48   UBC_HUMAN        1      2\n"
    f"{ATOM}\n{OTHER}\n"
    "ATOM      3  C   GLY A   2       2.500   3.500   4.500  1.00 60.00           C\nEND"
)
RECORD = {
    "uniprotAccession": "P0CG48",
    "entryId": "AF-P0CG48-F1",
    "isComplex": False,
    "isUniProt": True,
    "providerId": "GDM",
    "entityType": "protein",
    "latestVersion": 6,
    "uniprotStart": 1,
    "uniprotEnd": 2,
    "pdbUrl": MODEL,
}


@pytest.fixture
def replies(monkeypatch: pytest.MonkeyPatch) -> dict[str, str]:
    responses = {RCSB: EXPERIMENT, API: json.dumps([RECORD]), MODEL: PREDICTION}

    def download(url: str) -> tuple[bytes, None]:
        return responses.pop(url).encode(), None

    monkeypatch.setattr(_cache, "_download", download)
    return responses


def test_rcsb_inspection_and_cache(tmp_path: Path, replies: dict[str, str]) -> None:
    protein = Protein.from_rcsb("1ubq", cache_dir=tmp_path)
    assert protein.inspect().identifier == "1UBQ"
    assert protein.inspect().resolution == 1.8 * angstrom
    assert protein.inspect().chains == ("A", "B")
    assert protein.inspect().missing_residues == ("VAL B     3A",)
    assert "Not simulation-ready" in str(protein.inspect())
    assert protein.confidence is None and protein.plddt is None
    assert protein.path.read_text() == EXPERIMENT
    (asset,) = protein.assets
    assert asset.version == "PDB revision 3"
    assert asset.url == RCSB and "1UBQ" in asset.citation
    assert asset.sha256 == hashlib.sha256(EXPERIMENT.encode()).hexdigest()
    assert Protein.from_rcsb("1UBQ", cache_dir=tmp_path, offline=True) == protein
    assert RCSB not in replies


def test_missing_annotations_mean_unknown(tmp_path: Path, replies: dict[str, str]) -> None:
    replies[RCSB] = HEADER + f"REMARK   2 RESOLUTION. NOT APPLICABLE.\n{ATOM}\nEND"
    report = Protein.from_rcsb("1UBQ", cache_dir=tmp_path).inspect()
    assert report.resolution is None and report.missing_residues is None
    assert "unknown" in str(report.warnings)


def test_alphafold_inspection_and_cache(tmp_path: Path, replies: dict[str, str]) -> None:
    predicted = Protein.from_alphafold("p0cg48", cache_dir=tmp_path)
    assert predicted.plddt == (90.0, 60.0)
    assert (
        predicted.confidence == 75.0
    )  # Equal residue weights, despite unequal atom counts.
    assert predicted.inspect().resolution is None
    assert "Predicted" in str(predicted.inspect())
    assert "Not simulation-ready" in str(predicted.inspect())
    assert predicted.path.read_text() == PREDICTION
    assert [a.url for a in predicted.assets] == [API, MODEL]
    for asset in predicted.assets:
        assert asset.sha256 == hashlib.sha256(asset.path.read_bytes()).hexdigest()
        assert asset.version == "6"
        assert "CC BY 4.0" in asset.citation
    assert Protein.from_alphafold("P0CG48", cache_dir=tmp_path, offline=True) == predicted
    assert set(replies) == {RCSB}


@pytest.mark.parametrize("bad", ["../1UBQ", "1UBQ\n", "3Aß", "https://x", "1UBQ?x", "0AB1"])
def test_strict_pdb_id(bad: str, tmp_path: Path, replies: dict[str, str]) -> None:
    with pytest.raises(BioError, match="PDB ID"):
        Protein.from_rcsb(bad, cache_dir=tmp_path)
    assert RCSB in replies


@pytest.mark.parametrize("bad", ["P0CG48/../x", "P0CG48-1", "P0CG48?x", "P0CG48\n"])
def test_strict_accession(bad: str, tmp_path: Path, replies: dict[str, str]) -> None:
    with pytest.raises(BioError, match="UniProt"):
        Protein.from_alphafold(bad, cache_dir=tmp_path)
    assert API in replies


@pytest.mark.parametrize(
    "reply",
    [
        "invalid JSON",
        "{}",
        "[]",
        json.dumps([RECORD, RECORD]),
        json.dumps([{**RECORD, "entryId": "AF-P0CG48-F2"}]),
        json.dumps([{**RECORD, "uniprotAccession": "Q12345"}]),
        json.dumps([{**RECORD, "isComplex": True}]),
        json.dumps([{**RECORD, "providerId": "other"}]),
        json.dumps([{**RECORD, "isUniProt": False}]),
        json.dumps([{**RECORD, "uniprotSequence": "AAA"}]),
        json.dumps([{**RECORD, "latestVersion": True}]),
        json.dumps([{**RECORD, "uniprotEnd": -1}]),
        json.dumps([{**RECORD, "pdbUrl": "https://localhost/model.pdb"}]),
    ],
)
def test_untrusted_or_ambiguous_prediction(
    reply: str, tmp_path: Path, replies: dict[str, str]
) -> None:
    replies[API] = reply
    with pytest.raises(BioError, match="AlphaFold"):
        Protein.from_alphafold("P0CG48", cache_dir=tmp_path)
    assert MODEL in replies
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize(
    "record",
    [
        EXPERIMENT.replace("1UBQ", "1ABC"),
        EXPERIMENT.replace("END", ""),
        EXPERIMENT.replace("1.000", "  nan"),
        EXPERIMENT.replace("1.000", "     "),
        EXPERIMENT.replace(" CA ", " CB "),
    ],
)
def test_bad_structure(record: str, tmp_path: Path, replies: dict[str, str]) -> None:
    replies[RCSB] = record
    with pytest.raises(BioError, match="PDB"):
        Protein.from_rcsb("1UBQ", cache_dir=tmp_path)


@pytest.mark.parametrize(
    "record",
    [
        PREDICTION.replace("P0CG48", "Q12345"),
        PREDICTION.replace("GLY A   2", "GLY A   1"),
        PREDICTION.replace("GLY A   2", "GLY A   3"),
        PREDICTION.replace("60.00", "  nan"),
        PREDICTION.replace("60.00", "     "),
        PREDICTION.replace("60.00", "  101"),
    ],
)
def test_unusable_model(record: str, tmp_path: Path, replies: dict[str, str]) -> None:
    replies[MODEL] = record
    with pytest.raises(BioError, match="AlphaFold"):
        Protein.from_alphafold("P0CG48", cache_dir=tmp_path)
