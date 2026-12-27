"""No external access. Exercise public search, evidence and selection boundaries."""

import hashlib
import json
from collections.abc import Iterator
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku.bio import BioError
from kidepolku.bio._cache import _host
from kidepolku.studio._science import Data
from kidepolku.studio._server import Session

pytest.importorskip("rdkit")
_DOWNLOAD = "kidepolku.bio._cache._download"
_SOURCE = "https://rest.uniprot.org/uniprotkb/search"
_ACCESSION = "P01308"


@pytest.fixture
def session(tmp_path: Path) -> Iterator[Session]:
    s = Session(tmp_path / "runs", tmp_path / "cache", False)
    try:
        yield s
    finally:
        s.pool.shutdown()


def _protein() -> Data:
    # Artificial sequence and intervals. These do not describe the live accession.
    return dict(
        primaryAccession=_ACCESSION,
        entryType="UniProtKB reviewed (Swiss-Prot)",
        organism=dict(scientificName="Example species"),
        proteinDescription=dict(recommendedName=dict(fullName=dict(value="Test parent"))),
        sequence=dict(value="ACDEFGHI", length=8),
        uniProtKBCrossReferences=[dict(database="PDB", id="1UBQ")],
        features=[
            dict(type="Chain"),
            dict(
                type="Peptide",
                description="Test peptide 2",
                location=dict(
                    start=dict(modifier="UNKNOWN"), end=dict(value=6, modifier="EXACT")
                ),
            ),
            dict(
                type="Peptide",
                description="Test peptide",
                featureId="PRO_0000000001",
                location=dict(
                    start=dict(value=2, modifier="EXACT"),
                    end=dict(value=5, modifier="EXACT"),
                ),
            ),
        ],
    )


def test_discovery_uses_provider_cursor_and_checked_record(session: Session) -> None:
    raw = json.dumps(_protein()).encode()
    calls = []

    def download(
        url: str, *, pagination: dict[str, str] | None = None
    ) -> tuple[bytes, str]:
        assert _host(url) == "rest.uniprot.org"
        calls.append(url)
        if pagination is None:
            assert url.endswith(f"/{_ACCESSION}.json")
            return raw, "2026_01"
        assert "ft_peptide%3A%22Test%20peptide%22" in url
        link = f'<{_SOURCE}?q=test&cursor=next_2>; rel="next"' if len(calls) == 1 else ""
        pagination.update({"X-Total-Results": "9", "Link": link})
        return json.dumps({"results": [_protein()]}).encode(), "2026_01"

    with patch(_DOWNLOAD, side_effect=download):
        query = dict(scope="peptides", query="Test peptide")
        page = session.dispatch("discover", query)
        assert page["total"] == 9 and page["next"] == "next_2"
        hit = page["rows"][0]
        assert hit["title"] == "Test parent" and hit["reviewed"]
        assert hit["peptides"][0]["name"] == "Test peptide"
        assert hit["peptides"][1]["start"] is None
        assert (
            session.dispatch("discover", dict(**query, cursor=page["next"]))["next"] is None
        )
        assert calls[-1].endswith("&cursor=next_2")
        request = dict(kind="uniprot", id=hit["id"])
        detail = session.dispatch("database-record", request)
        assert detail["sequence"] == "ACDEFGHI"
        assert detail["pdb"] == ["1UBQ"]
        assert detail["evidence"][0]["sha256"] == hashlib.sha256(raw).hexdigest()
        assert len(calls) == 3
        session.offline = True
        assert session.dispatch("database-record", request) == detail
        assert len(calls) == 3


def test_bad_uniprot_records_and_next_link(session: Session) -> None:
    record = _protein()
    target = ""

    def download(url: str, *, pagination: dict[str, str]) -> tuple[bytes, None]:
        pagination.update({"Link": target, "X-Total-Results": "1"})
        return json.dumps(dict(results=[record])).encode(), None

    with patch(_DOWNLOAD, side_effect=download):
        with pytest.raises(BioError, match="accession"):
            session.dispatch("discover", dict(scope="proteins", query="P01178"))
        target = '<https://other.invalid/search?cursor=abc>; rel="next"'
        with pytest.raises(BioError, match="pagination"):
            session.dispatch("discover", dict(scope="proteins", query="example"))
        target = ""
        record["features"][2]["location"]["end"]["value"] = 99
        with pytest.raises(BioError, match="Incomplete"):
            session.dispatch("discover", dict(scope="peptides", query="example"))


def test_structure_groups_and_coordinates(session: Session) -> None:
    entry = dict(pdb_id="1ubq", title="Example PDB", experimental_method=["X-ray"])
    group = dict(groupValue="1ubq", doclist=dict(docs=[entry]))
    raw = json.dumps(dict(grouped=dict(pdb_id=dict(ngroups=1, groups=[group])))).encode()
    pdb = (
        "HEADER".ljust(62) + "1UBQ\nREMARK   2 RESOLUTION.    1.80 ANGSTROMS.\n"
        "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 10.00           C\nEND\n"
    ).encode()
    with patch(_DOWNLOAD, side_effect=[(raw, None), (raw, None), (pdb, None)]) as fetch:
        hit = session.dispatch("discover", dict(scope="structures", query="1UBQ"))["rows"][
            0
        ]
        assert hit["id"] == "1UBQ" and hit["method"] == "X-ray"
        assert _host(fetch.call_args.args[0]) == "www.ebi.ac.uk"
        with pytest.raises(BioError, match="identifier"):
            session.dispatch("discover", dict(scope="structures", query="1AAA"))
        detail = session.dispatch("database-record", dict(kind="pdb", id=hit["id"]))
        assert detail["pdb_text"].encode() == pdb
        assert detail["resolution_nm"] == pytest.approx(0.18)
        assert detail["evidence"][0]["sha256"] == hashlib.sha256(pdb).hexdigest()


@pytest.mark.parametrize(
    "data",
    [
        dict(scope="proteins", query=""),
        dict(scope="peptides", query="x&size=1000"),
        dict(scope="structures", query="https://invalid.example"),
        dict(scope="proteins", query="test", cursor="abc&query=other"),
        dict(scope="structures", query="test", page=False),
        dict(scope="other", query="test"),
    ],
)
def test_reject_unsafe_requests_and_offline_queries(session: Session, data: Data) -> None:
    with patch(_DOWNLOAD) as network:
        with pytest.raises(ValueError):
            session.dispatch("discover", data)
        with pytest.raises(ValueError):
            session.dispatch("database-record", dict(kind="pdb", id="../1UBQ"))
        session.offline = True
        with pytest.raises(BioError, match="offline"):
            session.dispatch("discover", dict(scope="proteins", query="insulin"))
        network.assert_not_called()


@pytest.mark.parametrize(
    ("query", "kind", "normal", "also"),
    [
        ("aspirin", "name", "aspirin", []),
        ("  Vitamin   C ", "name", "Vitamin C", []),
        ("(S)-butan-2-ol", "name", "(S)-butan-2-ol", []),
        ("N-methylaniline", "name", "N-methylaniline", []),
        ("1,4-dioxane", "name", "1,4-dioxane", []),
        ("5-fluorouracil", "name", "5-fluorouracil", []),
        ("insulin", "name", "insulin", []),
        # Letters that are SMILES and a formula, or SMILES and a name.
        ("CO", "formula", "CO", ["smiles"]),
        ("NO", "formula", "NO", ["smiles"]),
        ("CCO", "smiles", "CCO", ["name"]),
        ("SOS", "smiles", "SOS", ["name"]),
        ("C", "smiles", "C", ["formula"]),
        ("CBr", "smiles", "CBr", ["formula"]),
        ("OC", "smiles", "OC", ["formula"]),
        # Formulas, one of them in the shape of a UniProt accession.
        ("H2O", "formula", "H2O", []),
        ("C8H10", "formula", "C8H10", []),
        ("C₈H₁₀", "formula", "C8H10", []),
        ("NaCl", "formula", "NaCl", []),
        ("TiO2", "formula", "TiO2", []),
        ("C60", "formula", "C60", []),
        ("HIV", "formula", "HIV", ["name"]),
        ("C9H8O4", "formula", "C9H8O4", ["uniprot"]),
        ("C6H6O2", "formula", "C6H6O2", ["uniprot"]),
        ("P01308", "uniprot", "P01308", []),
        ("p0cg48", "uniprot", "P0CG48", []),
        ("A0A024R1R8", "uniprot", "A0A024R1R8", []),
        ("AF-P0CG48-F1", "uniprot", "P0CG48", []),
        # Structures.
        ("1UBQ", "pdb", "1UBQ", ["name"]),
        ("1ubq", "pdb", "1UBQ", ["name"]),
        ("4hhb", "pdb", "4HHB", ["name"]),
        ("PDB 1ubq", "pdb", "1UBQ", []),
        ("pdb_00001ubq", "pdb", "1UBQ", []),
        ("0ABC", "name", "0ABC", []),
        ("c1ccccc1", "smiles", "c1ccccc1", []),
        ("CC(=O)[O-].[Na+]", "smiles", "CC(=O)[O-].[Na+]", []),
        ("C[C@H](N)C(=O)O", "smiles", "C[C@H](N)C(=O)O", []),
        ("C1CC1", "smiles", "C1CC1", []),
        ("BSYNRYMUTXBXSQ-UHFFFAOYSA-N", "inchikey", "BSYNRYMUTXBXSQ-UHFFFAOYSA-N", []),
        ("bsynrymutxbxsq-uhfffaoysa-n", "inchikey", "BSYNRYMUTXBXSQ-UHFFFAOYSA-N", []),
    ],
)
def test_one_field_recognises_what_was_typed(
    session: Session, query: str, kind: str, normal: str, also: list[str]
) -> None:
    session.offline = True
    with patch(_DOWNLOAD) as network:
        found = session.dispatch("identify", dict(query=query))
        network.assert_not_called()
    assert found == dict(kind=kind, query=normal, also=also)


@pytest.mark.parametrize("query", ["", "   ", None, 7, "x" * 2001, "a\nb"])
def test_a_query_must_be_one_line_of_text(session: Session, query: object) -> None:
    with pytest.raises(BioError):
        session.dispatch("identify", dict(query=query))


def test_a_broken_smiles_is_explained(session: Session) -> None:
    # Brackets and bonds are no part of a name, so say what is wrong instead of searching.
    with pytest.raises(BioError, match="SMILES"):
        session.dispatch("identify", dict(query="CC(=O)O)c1cc"))
