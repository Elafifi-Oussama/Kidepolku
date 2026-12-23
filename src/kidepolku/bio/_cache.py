"""HTTPS-only retrieval of a fixed set of public records with local integrity checks."""

import hashlib
import json
import os
import re
import tempfile
import threading
import time
from collections.abc import Callable
from dataclasses import dataclass, field
from datetime import UTC, datetime
from email.utils import parsedate_to_datetime
from http.client import HTTPException
from importlib.metadata import version
from pathlib import Path
from typing import Any, TypeVar
from urllib.error import HTTPError
from urllib.parse import urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener

from ._common import ACCESSION, BioError

_T = TypeVar("_T")

PROPERTIES = "MolecularFormula,Charge,ConformerCount3D,SMILES"
SEARCH_PROPERTIES = (
    "Title,IUPACName,MolecularFormula,Charge,ConformerCount3D,SMILES,InChIKey"
)
SEARCH_LIMIT = 25
_ROUTES = {
    "files.rcsb.org": r"/download/[1-9][A-Z0-9]{3}\.pdb",
    "alphafold.ebi.ac.uk": (
        rf"/api/prediction/{ACCESSION}|/files/AF-{ACCESSION}-F1-model_v[1-9][0-9]{{0,3}}\.pdb"
    ),
    "rest.uniprot.org": rf"/uniprotkb/{ACCESSION}\.json",
    "pubchem.ncbi.nlm.nih.gov": (
        r"/rest/pug/compound/(?:cid/[1-9][0-9]{0,9}|name/(?:%28[RS]%29-)?[a-z0-9](?:[a-z0-9-]|%20){0,79})"
        rf"/property/{PROPERTIES}/JSON"
        r"|/rest/pug/compound/smiles/cids/JSON\?smiles=(?:[A-Za-z0-9.-]|%(?:2[3589BF]|3D|40|5[BCD])){1,256}"
        r"|/rest/pug/compound/fastformula/[A-Z][A-Za-z0-9]{0,99}/cids/JSON"
        r"|/rest/pug/compound/name/(?:[A-Za-z0-9-]|%2[089BC]|%5[BD]){1,100}/cids/JSON\?name_type=(?:word|complete)"
        rf"|/rest/pug/compound/cid/[1-9][0-9]{{0,9}}(?:,[1-9][0-9]{{0,9}}){{0,{SEARCH_LIMIT - 1}}}"
        rf"/property/{SEARCH_PROPERTIES}/JSON"
    ),
}
_LIMIT = 12 * 1024 * 1024
_TIMEOUT = 15
_AGENT = f"Kidepolku/{version('kidepolku')} (public scientific record inspection)"
_GATE = threading.Lock()
_NEXT: dict[str, float] = {}


@dataclass(frozen=True)
class Asset:
    """An exact response and its immutable retrieval metadata."""

    path: Path
    source: str
    url: str
    fetched_at: str
    version: str | None
    citation: str
    sha256: str
    data: bytes = field(repr=False)


class _NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, *args: Any, **kwargs: Any) -> Request | None:
        # Even a redirect from a trusted host must not select the next destination.
        return None


def _host(url: str) -> str:
    parts = urlsplit(url)
    route = _ROUTES.get(parts.netloc)
    if (
        route is None
        or url
        != f"https://{parts.netloc}{parts.path}"
        + (f"?{parts.query}" if parts.query else "")
        or not re.fullmatch(route, url.removeprefix(f"https://{parts.netloc}"))
    ):
        raise BioError("Only supported official HTTPS record URLs are allowed.")
    return parts.netloc


def _retry_delay(value: str) -> float:
    # RFC 9110 permits either a number of seconds or an HTTP date.
    if value.isdecimal() and len(value) <= 10:
        return max(60, int(value))
    try:
        until = parsedate_to_datetime(value)
        return max(60.0, (until - datetime.now(UTC)).total_seconds())
    except (ValueError, TypeError, OverflowError):
        return 60.0


def _download(url: str) -> tuple[bytes, str | None]:
    host = _host(url)
    request = Request(url, headers={"User-Agent": _AGENT, "Accept-Encoding": "identity"})
    # Serialize misses in this process. Do not retry failed requests automatically.
    with _GATE:
        wait = _NEXT.get(host, 0) - time.monotonic()
        if wait > 1:
            raise BioError(
                f"{host} requested a pause. Try again later or use cached records."
            )
        if wait > 0:
            time.sleep(wait)
        _NEXT[host] = time.monotonic() + 1
        try:
            with build_opener(_NoRedirect()).open(request, timeout=_TIMEOUT) as response:
                if response.status != 200:
                    raise BioError(f"Unexpected HTTP {response.status} from {host}.")
                if host == "pubchem.ncbi.nlm.nih.gov":
                    signal = (response.getheader("X-Throttling-Control") or "").lower()
                    if "black" in signal or "red" in signal:
                        _NEXT[host] = time.monotonic() + 60
                    elif "yellow" in signal:
                        _NEXT[host] = time.monotonic() + 5
                length = response.getheader("Content-Length")
                if length is not None and (
                    not length.isdecimal() or len(length) > 10 or int(length) > _LIMIT
                ):
                    raise BioError(f"Invalid or excessive download size from {host}.")
                data: bytes = response.read(_LIMIT + 1)
                if (
                    not data
                    or len(data) > _LIMIT
                    or (length is not None and len(data) != int(length))
                ):
                    raise BioError(f"Empty, oversized or incomplete download from {host}.")
                release = (
                    response.getheader("X-UniProt-Release")
                    if host == "rest.uniprot.org"
                    else None
                )
                return data, release
        except HTTPError as exc:
            exc.close()
            if exc.code in (429, 503):
                delay = exc.headers.get("Retry-After", "")
                _NEXT[host] = time.monotonic() + _retry_delay(delay)
                raise BioError(
                    f"{host} returned HTTP {exc.code}. Respect Retry-After and try later."
                ) from exc
            raise BioError(
                f"HTTP {exc.code} from {host}. Check the identifier and format availability. Redirects are disabled."
            ) from exc
        except (OSError, HTTPException) as exc:
            raise BioError(
                f"Cannot retrieve data from {host}. Check connectivity or use a cached record."
            ) from exc


def _record_version(host: str, data: bytes) -> str | None:
    if host == "files.rcsb.org":
        revision = re.search(rb"^REVDAT +([0-9]+) ", data, re.MULTILINE)
        if revision:
            return "PDB revision " + revision[1].decode("ascii")
    if host == "alphafold.ebi.ac.uk":
        try:
            records = json.loads(data)
            if (
                isinstance(records, list)
                and len(records) == 1
                and isinstance(records[0], dict)
            ):
                latest = records[0].get("latestVersion")
                if type(latest) is int:
                    return str(latest)
        except (ValueError, RecursionError):
            pass
    return None


def _read(path: Path, url: str, source: str, citation: str, version: str | None) -> Asset:
    meta = path.parent / "metadata.json"
    try:
        if path.parent.is_symlink() or meta.is_symlink() or path.is_symlink():
            raise ValueError
        if not path.is_file() or not meta.is_file() or meta.stat().st_size > 16384:
            raise ValueError
        record = json.loads(meta.read_bytes())
        with path.open("rb") as stream:
            data = stream.read(_LIMIT + 1)
        if not data or len(data) > _LIMIT or not isinstance(record, dict):
            raise ValueError
        saved = record["version"]
        timestamp = record["fetched_at"]
        if (
            record["url"] != url
            or record["source"] != source
            or record["citation"] != citation
            or (saved is not None and not isinstance(saved, str))
            or (version is not None and saved != version)
            or datetime.fromisoformat(timestamp).tzinfo is None
            or hashlib.sha256(data).hexdigest() != record["sha256"]
        ):
            raise ValueError
    except (KeyError, TypeError, ValueError, OSError, RecursionError) as exc:
        raise BioError(
            f"Invalid cache entry or SHA-256 mismatch in {path.parent}. Use a fresh cache directory."
        ) from exc
    return Asset(path, source, url, timestamp, saved, citation, record["sha256"], data)


def fetch(
    url: str,
    *,
    source: str,
    parse: Callable[[Asset], _T],
    citation: str,
    cache_dir: Path | str | None = None,
    offline: bool = False,
    version: str | None = None,
) -> _T:
    """Parse before publication, including when a server sends a 200 error page."""
    host = _host(url)
    if cache_dir is None:
        base = os.environ.get("XDG_CACHE_HOME")
        cache_dir = (
            (Path(base) if base and Path(base).is_absolute() else Path.home() / ".cache")
            / "kidepolku"
            / "bio"
        )
    root = Path(cache_dir)
    key = hashlib.sha256(url.encode("ascii")).hexdigest()
    directory = root / key
    path = directory / ("record.pdb" if url.endswith(".pdb") else "record.json")
    if directory.exists() or directory.is_symlink():
        return parse(_read(path, url, source, citation, version))
    if offline:
        raise BioError(f"Offline cache miss for {url}. Fetch once with offline=False.")
    data, release = _download(url)
    asset = Asset(
        path,
        source,
        url,
        datetime.now(UTC).isoformat(),
        version or release or _record_version(host, data),
        citation,
        hashlib.sha256(data).hexdigest(),
        data,
    )
    parsed = parse(asset)
    record = {
        "source": source,
        "url": url,
        "citation": citation,
        "version": asset.version,
        "fetched_at": asset.fetched_at,
        "sha256": asset.sha256,
    }
    try:
        root.mkdir(mode=0o700, parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=root) as tmp:
            staging = Path(tmp)
            (staging / path.name).write_bytes(data)
            (staging / "metadata.json").write_text(
                json.dumps(record, indent=2) + "\n", encoding="utf-8"
            )
            try:
                staging.rename(directory)
                return parsed
            except OSError:
                # A concurrent writer may already have published this URL.
                if not directory.is_dir():
                    raise
    except OSError as exc:
        raise BioError(f"Cannot write {root}. Choose a writable cache_dir.") from exc
    return parse(_read(path, url, source, citation, version))
