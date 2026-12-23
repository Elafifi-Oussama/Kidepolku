"""Page through PubChem names and bind an explicit CID to two cached responses."""

from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import quote

from ..units import Quantity
from ._cache import SEARCH_LIMIT, SEARCH_PROPERTIES, Asset, fetch
from ._common import BioError, json_record
from .ligand import Ligand

_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
_SOURCE = "PubChem PUG REST"
_CITATION = "NCBI PubChem Compound via PUG REST. Kim et al. (2018), https://doi.org/10.1093/nar/gky294"


@dataclass(frozen=True)
class CompoundMatch:
    """One public structure record, including unavailable fields as None."""

    cid: int
    title: str | None
    iupac_name: str | None
    formula: str
    charge: Quantity
    inchikey: str | None
    smiles: str | None
    has_3d: bool | None

    @property
    def url(self) -> str:
        """Open this specific CID for structure and synonym review."""
        return f"https://pubchem.ncbi.nlm.nih.gov/compound/{self.cid}"


@dataclass(frozen=True)
class SearchChoice:
    """The search snapshot behind a CID chosen by the researcher."""

    query: str
    exact: bool
    page: int
    page_size: int
    total: int
    index_url: str
    index_sha256: str
    index_fetched_at: str
    title: str | None
    iupac_name: str | None
    inchikey: str | None


@dataclass(frozen=True)
class CompoundSearch:
    """A page of distinct CIDs. An exact title match is still only a candidate."""

    query: str
    exact: bool
    page: int
    page_size: int
    total: int
    matches: tuple[CompoundMatch, ...]
    index: Asset = field(repr=False)
    records: Asset = field(repr=False)

    @property
    def pages(self) -> int:
        """Number of pages in this CID snapshot."""
        return (self.total + self.page_size - 1) // self.page_size

    def __str__(self) -> str:
        return self.describe()

    def describe(self, *, details: bool = False) -> str:
        """Display scientific names without truncating chemical distinctions."""
        lines = [
            f"PubChem {'complete name' if self.exact else 'word'} matches for {self.query!r} | {self.total} CIDs | page {self.page}/{self.pages}",
            "Review the structure, charge and stereochemistry. No compound selected.",
        ]
        for row in self.matches:
            note = " | multiple components" if "." in (row.smiles or "") else ""
            lines.extend(
                (
                    f"CID {row.cid} | {row.title or 'Title unavailable'} | {row.formula} | {row.charge}{note}",
                    f"  IUPAC  {row.iupac_name or 'unavailable'}",
                    f"  InChIKey  {row.inchikey or 'unavailable'}",
                )
            )
            if details:
                lines.extend((f"  SMILES  {row.smiles or 'unavailable'}", f"  {row.url}"))
        return "\n".join(lines)

    def choose(self, *, cid: int) -> Ligand:
        """Choose by displayed CID, never by rank, formula or name."""
        if type(cid) is not int or cid not in {m.cid for m in self.matches}:
            raise BioError("Choose an integer CID from the displayed page.")
        self._verify()
        return self._selected(cid)

    def save_html(self, path: str | Path) -> Path:
        """Save a new offline review page. Install RDKit for 2D drawings."""
        from ._compound_view import render

        self._verify()
        target = Path(path)
        if target.suffix.lower() != ".html":
            raise BioError("Choose a new .html file for the compound page.")
        text = render(self)
        with target.open("x", encoding="utf-8", newline="\n") as out:
            out.write(text)
        return target

    def _verify(self) -> None:
        if (
            _snapshot(
                self.query, self.page, self.page_size, self.index, self.records, self.exact
            )
            != self
        ):
            raise BioError("Changed PubChem search results.")

    def _selected(self, cid: int) -> Ligand:
        match = next((m for m in self.matches if m.cid == cid), None)
        if match is None:
            raise BioError("CID absent from the PubChem page.")
        choice = SearchChoice(
            self.query,
            self.exact,
            self.page,
            self.page_size,
            self.total,
            self.index.url,
            self.index.sha256,
            self.index.fetched_at,
            match.title,
            match.iupac_name,
            match.inchikey,
        )
        return Ligand(
            cid,
            match.formula,
            match.charge,
            match.smiles,
            match.has_3d,
            (self.records, self.index),
            search_choice=choice,
        )


def _index_url(name: str, page: int, size: int, exact: bool) -> str:
    if type(exact) is not bool:
        raise BioError("Choose exact=True or exact=False.")
    if (
        type(page) is not int
        or page < 1
        or type(size) is not int
        or not 1 <= size <= SEARCH_LIMIT
    ):
        raise BioError(
            f"Use a positive page number and page_size from 1 to {SEARCH_LIMIT}."
        )
    if (
        not isinstance(name, str)
        or not re.fullmatch(r"[a-zA-Z0-9(),+\[\] -]{1,100}", name)
        or not re.search("[A-Za-z]", name)
        or name.strip() != name
    ):
        raise BioError(
            "Enter a compound name such as caffeine, o-xylene or (S)-butan-2-ol."
        )
    return f"{_BASE}/name/{quote(name, safe='')}/cids/JSON?name_type={'complete' if exact else 'word'}"


def _ids(asset: Asset) -> list[int]:
    data = json_record(asset.data, "PubChem").get("IdentifierList")
    ids = data.get("CID") if isinstance(data, dict) else None
    if (
        not isinstance(ids, list)
        or not ids
        or any(type(cid) is not int or not 0 < cid < 10**10 for cid in ids)
        or len(set(ids)) != len(ids)
    ):
        raise BioError("Expected distinct positive PubChem CIDs.")
    return ids


def _slice(ids: list[int], page: int, size: int) -> tuple[list[int], str]:
    batch = ids[(page - 1) * size : page * size]
    if not batch:
        raise BioError(f"Page {page} is outside these {len(ids)} results.")
    path = ",".join(map(str, batch))
    return batch, f"{_BASE}/cid/{path}/property/{SEARCH_PROPERTIES}/JSON"


def _text(value: object) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str) or not value.isprintable() or not value.strip():
        raise BioError("Invalid PubChem name or InChIKey.")
    return value


def _snapshot(
    name: str, page: int, size: int, index: Asset, records: Asset, exact: bool
) -> CompoundSearch:
    url = _index_url(name, page, size, exact)
    ids = _ids(index)
    batch, properties = _slice(ids, page, size)
    for asset, expected in ((index, url), (records, properties)):
        if (
            asset.url != expected
            or asset.source != _SOURCE
            or asset.citation != _CITATION
            or hashlib.sha256(asset.data).hexdigest() != asset.sha256
        ):
            raise BioError("Changed PubChem search source or response.")
    table = json_record(records.data, "PubChem").get("PropertyTable")
    rows = table.get("Properties") if isinstance(table, dict) else None
    if not isinstance(rows, list) or len(rows) != len(batch):
        raise BioError("Incomplete PubChem page. Cannot establish the candidate list.")
    found = {}
    for entry in rows:
        if not isinstance(entry, dict):
            raise BioError("Invalid PubChem compound record.")
        record = Ligand._entry(records, entry, name)
        if record.cid in found or record.cid not in batch:
            raise BioError("Duplicate or unexpected PubChem CID in property response.")
        key = _text(entry.get("InChIKey"))
        if key and not re.fullmatch("[A-Z]{14}-[A-Z]{10}-[A-Z]", key):
            raise BioError("Malformed PubChem InChIKey.")
        found[record.cid] = CompoundMatch(
            record.cid,
            _text(entry.get("Title")),
            _text(entry.get("IUPACName")),
            record.formula,
            record.charge,
            key,
            record.smiles,
            record.has_3d,
        )
    # Keep PubChem's page boundaries. Promote exact titles only within this page.
    ordered = [found[cid] for cid in batch]
    ordered.sort(key=lambda hit: (hit.title or "").casefold() != name.casefold())
    return CompoundSearch(name, exact, page, size, len(ids), tuple(ordered), index, records)


def verify_choice(ligand: Ligand) -> None:
    """Rebuild the selection before trusting it to create a geometry."""
    choice = ligand.search_choice
    if choice is None or len(ligand.assets) != 2:
        raise BioError("Missing PubChem search evidence.")
    records, index = ligand.assets
    results = _snapshot(
        choice.query, choice.page, choice.page_size, index, records, choice.exact
    )
    if results._selected(ligand.cid) != ligand:
        raise BioError("Changed PubChem selection or identity.")


def search(
    name: str,
    page: int,
    size: int,
    cache_dir: Path | str | None,
    offline: bool,
    exact: bool,
) -> CompoundSearch:
    """Fetch only one bounded property page and reuse the CID list offline."""

    def parse_index(asset: Asset) -> tuple[Asset, list[int]]:
        return asset, _ids(asset)

    index, ids = fetch(
        _index_url(name, page, size, exact),
        source=_SOURCE,
        citation=_CITATION,
        parse=parse_index,
        cache_dir=cache_dir,
        offline=offline,
    )
    _, url = _slice(ids, page, size)
    return fetch(
        url,
        source=_SOURCE,
        citation=_CITATION,
        parse=lambda records: _snapshot(name, page, size, index, records, exact),
        cache_dir=cache_dir,
        offline=offline,
    )
