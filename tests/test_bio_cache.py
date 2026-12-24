"""No external connections. Exercise the policy below the public record parsers."""

import json
import time
from datetime import UTC, datetime, timedelta
from email.message import Message
from email.utils import format_datetime
from pathlib import Path
from unittest.mock import MagicMock, patch
from urllib.error import HTTPError, URLError

import pytest

from kidepolku.bio import Asset, BioError, Protein
from kidepolku.bio import _cache as cache

URL = "https://files.rcsb.org/download/1UBQ.pdb"
PUB = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2519/property/MolecularFormula,Charge,ConformerCount3D,SMILES/JSON"


@pytest.fixture(autouse=True)
def reset_clock(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(cache, "_NEXT", {})


@pytest.mark.parametrize(
    "url",
    [
        "http://files.rcsb.org/download/1UBQ.pdb",
        "https://files.rcsb.org@localhost/download/1UBQ.pdb",
        "https://files.rcsb.org:8443/download/1UBQ.pdb",
        "https://files.rcsb.org.example/download/1UBQ.pdb",
        "https://127.0.0.1/download/1UBQ.pdb",
        "file:///etc/hosts",
        URL + "?next=other",
        URL + "#fragment",
        URL + "/../test",
        URL + "\n",
        "https://alphafold.ebi.ac.uk/files/AF-P0CG48-F1-model_v6.pdb%2fother",
    ],
)
def test_url_scope(url: str) -> None:
    with (
        patch.object(cache, "build_opener") as opener,
        pytest.raises(BioError, match="official"),
    ):
        cache._download(url)
    opener.assert_not_called()


def response(data: bytes, headers: dict[str, str]) -> MagicMock:
    obj = MagicMock()
    obj.status = 200
    obj.read.return_value = data
    obj.getheader.side_effect = headers.get
    obj.__enter__.return_value = obj
    return obj


def test_headers_bounded_read_and_pacing() -> None:
    obj = response(b"{}", {"Content-Length": "2", "X-UniProt-Release": "2026_04"})
    with (
        patch.object(cache, "build_opener") as opener,
        patch.object(time, "sleep") as pause,
    ):
        opened = opener.return_value.open
        opened.return_value = obj
        for _ in range(2):
            assert cache._download("https://rest.uniprot.org/uniprotkb/P0CG48.json") == (
                b"{}",
                "2026_04",
            )
        assert 0 < pause.call_args.args[0] <= 1
        assert opened.call_args.args[0].get_header("User-agent").startswith("Kidepolku/")
        assert 0 < opened.call_args.kwargs["timeout"] <= 30
        assert obj.read.call_args.args[0] == cache._LIMIT + 1
        handler = opener.call_args.args[0]
        assert isinstance(handler, cache._NoRedirect)
        assert (
            handler.redirect_request(None, None, 302, "", {}, "https://example.org") is None
        )


@pytest.mark.parametrize(
    ("data", "headers"),
    [
        (b"", {}),
        (b"12345", {}),
        (b"123", {"Content-Length": "4"}),
        (b"123", {"Content-Length": "5"}),
        (b"123", {"Content-Length": "-1"}),
    ],
)
def test_size_boundary(data: bytes, headers: dict[str, str]) -> None:
    with patch.object(cache, "_LIMIT", 4), patch.object(cache, "build_opener") as opener:
        opener.return_value.open.return_value = response(data, headers)
        with pytest.raises(BioError, match="size|incomplete"):
            cache._download(URL)


@pytest.mark.parametrize("status", [429, 503])
def test_retry_after(status: int) -> None:
    headers = Message()
    headers["Retry-After"] = "200"
    with patch.object(cache, "build_opener") as opener:
        opener.return_value.open.side_effect = HTTPError(URL, status, "busy", headers, None)
        with pytest.raises(BioError, match="try later"):
            cache._download(URL)
        assert cache._NEXT["files.rcsb.org"] - time.monotonic() > 190
        with pytest.raises(BioError, match="pause"):
            cache._download(URL)
        assert opener.return_value.open.call_count == 1
    future = format_datetime(datetime.now(UTC) + timedelta(seconds=180), usegmt=True)
    assert 170 < cache._retry_delay(future) <= 180
    assert cache._retry_delay("unexpected") == 60


@pytest.mark.parametrize("signal", ["Yellow", "Red", "Black"])
def test_pubchem_throttling(signal: str) -> None:
    with patch.object(cache, "build_opener") as opener:
        opener.return_value.open.return_value = response(
            b"{}", {"X-Throttling-Control": f"Service status: {signal}"}
        )
        cache._download(PUB)
        with pytest.raises(BioError, match="pause"):
            cache._download(PUB)
        assert opener.return_value.open.call_count == 1


@pytest.mark.parametrize(
    "error",
    [
        TimeoutError(),
        URLError("unavailable"),
        HTTPError(URL, 404, "missing", Message(), None),
    ],
)
def test_network_failure_leaves_no_files(tmp_path: Path, error: Exception) -> None:
    with patch.object(cache, "build_opener") as opener:
        opener.return_value.open.side_effect = error
        with pytest.raises(BioError, match="files.rcsb.org"):
            Protein.from_rcsb("1UBQ", cache_dir=tmp_path)
        assert not list(tmp_path.iterdir())


def snapshot(root: Path, offline: bool) -> Asset:
    return cache.fetch(
        URL,
        source="RCSB PDB",
        citation="citation",
        cache_dir=root,
        offline=offline,
        parse=lambda x: x,
    )


def test_offline_miss_never_calls_transport(tmp_path: Path) -> None:
    with (
        patch.object(cache, "_download") as transport,
        pytest.raises(BioError, match="Offline"),
    ):
        snapshot(tmp_path, True)
    transport.assert_not_called()


@pytest.mark.parametrize(
    "change",
    ["body", "url", "source", "citation", "sha256", "fetched_at", "symlink", "missing"],
)
def test_reject_modified_cache(tmp_path: Path, change: str) -> None:
    with patch.object(cache, "_download", return_value=(b"example", None)) as transport:
        asset = snapshot(tmp_path, False)
        meta = asset.path.with_name("metadata.json")
        if change == "body":
            asset.path.write_bytes(b"other")
        elif change == "missing":
            meta.unlink()
        elif change == "symlink":
            original = asset.path.rename(tmp_path / "original")
            asset.path.symlink_to(original)
        else:
            record = json.loads(meta.read_bytes())
            record[change] = "wrong"
            meta.write_text(json.dumps(record))
        with pytest.raises(BioError, match="SHA-256"):
            snapshot(tmp_path, True)
        transport.assert_called_once()


def test_compound_page_waits_after_successful_yellow_lookup(tmp_path: Path) -> None:
    from kidepolku import Ligand

    ids = json.dumps({"IdentifierList": {"CID": [297]}}).encode()
    records = json.dumps(
        {
            "PropertyTable": {
                "Properties": [
                    {
                        "CID": 297,
                        "Title": "Methane",
                        "MolecularFormula": "CH4",
                        "Charge": 0,
                        "SMILES": "C",
                    }
                ]
            }
        }
    ).encode()
    with (
        patch.object(cache, "build_opener") as opener,
        patch.object(time, "sleep") as pause,
    ):
        opened = opener.return_value.open
        opened.side_effect = [
            response(
                ids,
                {
                    "X-Throttling-Control": "Request Count status: Green, Service status: Yellow (63%)"
                },
            ),
            response(records, {}),
        ]
        hits = Ligand.search(formula="CH4", cache_dir=tmp_path)
        assert hits.matches[0].cid == 297
        assert hits == Ligand.search(formula="CH4", cache_dir=tmp_path, offline=True)
        assert opened.call_count == 2
        pause.assert_called_once()
        assert 4 < pause.call_args.args[0] <= 5


def test_studio_defers_only_unsent_requests(tmp_path: Path) -> None:
    pytest.importorskip("rdkit")
    from kidepolku.studio._server import Session

    session = Session(tmp_path / "runs", tmp_path / "cache", False)
    query = dict(mode="exact", query="methane", page=1)
    ids = json.dumps({"IdentifierList": {"CID": [297]}}).encode()
    headers = Message()
    headers["Retry-After"] = "120"
    with patch.object(cache, "build_opener") as opener:
        opened = opener.return_value.open
        opened.side_effect = [
            response(ids, {"X-Throttling-Control": "Service status: Red"}),
            HTTPError(PUB, 429, "busy", headers, None),
        ]
        pending = session.dispatch("search", query)
        assert pending["deferred"] and 59 <= pending["wait"] <= 60
        assert opened.call_count == 1
        cache._NEXT.clear()  # Simulate the end of the service pause.
        assert session.dispatch("search", query) == {"deferred": False, "wait": 120}
        assert opened.call_count == 2
        assert "/cid/297/property/" in opened.call_args.args[0].full_url
    session.pool.shutdown()


def test_studio_distinguishes_empty_search_from_bad_gateway(tmp_path: Path) -> None:
    from io import BytesIO

    pytest.importorskip("rdkit")
    from kidepolku.studio._server import Session

    session = Session(tmp_path / "runs", tmp_path / "cache", False)
    query = dict(mode="exact", query="xylene", page=1)
    body = b'{"Fault":{"Code":"PUGREST.NotFound","Message":"No CID found"}}'
    with patch.object(cache, "build_opener") as opener, patch.object(time, "sleep"):
        opened = opener.return_value.open
        opened.side_effect = [
            HTTPError(PUB, 404, "not found", Message(), BytesIO(content))
            for content in [body, b"<html>not found</html>"]
        ]
        assert session.dispatch("search", query)["rows"] == []
        with pytest.raises(BioError, match="HTTP 404"):
            session.dispatch("search", query)
    session.pool.shutdown()
