"""Page through PubChem names, keys, formulas or structures and bind an explicit CID to two cached responses."""

from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import quote

from ..units import Quantity
from . import _cache
from ._cache import SEARCH_LIMIT, SEARCH_PROPERTIES, Asset, fetch
from ._common import BioError, json_record
from ._formula import molecular_formula
from .ligand import Ligand

_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
_SOURCE = "PubChem PUG REST"
_CITATION = "NCBI PubChem Compound via PUG REST. Kim et al. (2018), https://doi.org/10.1093/nar/gky294"
# No compound name has this shape, so a name search can recognise a key by itself.
INCHIKEY = re.compile("[A-Z]{14}-[A-Z]{10}-[A-Z]")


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
    by_formula: bool = False
    by_smiles: bool = False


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
    by_formula: bool = False
    by_smiles: bool = False

    @property
    def mode(self) -> str:
        """Show which PubChem lookup produced the CID list."""
        if self.by_smiles:
            return "SMILES"
        if INCHIKEY.fullmatch(self.query):
            return "InChIKey"
        return (
            "molecular formula"
            if self.by_formula
            else "complete name"
            if self.exact
            else "word"
        )

    @property
    def pages(self) -> int:
        """Number of pages in this CID snapshot."""
        return (self.total + self.page_size - 1) // self.page_size

    def __str__(self) -> str:
        return self.describe()

    def describe(self, *, details: bool = False) -> str:
        """Display scientific names without truncating chemical distinctions."""
        lines = [
            f"PubChem {self.mode} matches for {self.query!r} | {self.total} CIDs | page {self.page}/{self.pages}",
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
                self.query,
                self.page,
                self.page_size,
                self.index,
                self.records,
                self.exact,
                self.by_formula,
                self.by_smiles,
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
            self.by_formula,
            self.by_smiles,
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


def _structure(text: str | None) -> str:
    """Compare sanitised isomeric graphs, retaining isotope and stereo information."""
    from ._graph import chemistry

    if not isinstance(text, str) or not re.fullmatch(
        r"[a-zA-Z0-9@+\-=\[\]()#%/\\.]{1,256}", text
    ):
        raise BioError(
            "Use one SMILES string of up to 256 characters, without a name or atom maps."
        )
    chem = chemistry()
    params = chem.SmilesParserParams()
    params.parseName = False
    params.allowCXSMILES = False
    graph = chem.MolFromSmiles(text, params)
    if (
        graph is None
        or not graph.GetNumAtoms()
        or any(not a.GetAtomicNum() for a in graph.GetAtoms())
    ):
        raise BioError("Invalid SMILES structure.")
    return str(chem.MolToSmiles(graph, isomericSmiles=True))


def _suggest_names(prefix: object) -> list[str]:
    """Fetch transient spelling hints only. Never cache typing or choose a CID."""
    if not isinstance(prefix, str) or not re.fullmatch("[a-z][a-z0-9-]{2,39}", prefix):
        raise BioError("Use a short public name prefix.")
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/autocomplete/compound/{prefix}/json?limit=10"
    raw, _ = _cache._download(url)
    record = json_record(raw, "PubChem autocomplete")
    status = record.get("status")
    terms = record.get("dictionary_terms", {})
    names = terms.get("compound", []) if isinstance(terms, dict) else None
    if (
        not isinstance(status, dict)
        or status.get("code") != 0
        or not isinstance(names, list)
        or len(names) != record.get("total")
        or len(names) > 10
    ):
        raise BioError("Invalid PubChem suggestions.")
    return [
        name
        for name in names
        if isinstance(name, str)
        and name.lower().startswith(prefix)
        and name == name.strip()
        and re.fullmatch(r"[a-zA-Z0-9(),+\[\] -]{1,100}", name)
    ]


def _index_url(
    name: str, page: int, size: int, exact: bool, by_formula: bool, by_smiles: bool
) -> str:
    if any(type(flag) is not bool for flag in (exact, by_formula, by_smiles)):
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
    if by_smiles:
        if exact or by_formula:
            raise BioError("Specify only the SMILES query.")
        _structure(name)
        return f"{_BASE}/smiles/cids/JSON?smiles={quote(name, safe='')}"
    if by_formula:
        if exact or molecular_formula(name) != name:
            raise BioError(
                "Use a canonical molecular formula without the exact name option."
            )
        return f"{_BASE}/fastformula/{name}/cids/JSON"
    if isinstance(name, str) and INCHIKEY.fullmatch(name):
        return f"{_BASE}/inchikey/{name}/cids/JSON"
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


def _match(records: Asset, entry: object, query: str | int) -> CompoundMatch:
    """Check one row of a PubChem property table."""
    if not isinstance(entry, dict):
        raise BioError("Invalid PubChem compound record.")
    record = Ligand._entry(records, entry, query)
    key = _text(entry.get("InChIKey"))
    if key and not INCHIKEY.fullmatch(key):
        raise BioError("Malformed PubChem InChIKey.")
    return CompoundMatch(
        record.cid,
        _text(entry.get("Title")),
        _text(entry.get("IUPACName")),
        record.formula,
        record.charge,
        key,
        record.smiles,
        record.has_3d,
    )


def compound(
    cid: int, *, cache_dir: Path | str | None = None, offline: bool = False
) -> tuple[CompoundMatch, Asset]:
    """Read one compound with its title by CID, with the answer that it came from."""
    if type(cid) is not int or not 0 < cid < 10**10:
        raise BioError("Use a positive PubChem CID such as 2244.")

    def parse(asset: Asset) -> tuple[CompoundMatch, Asset]:
        table = json_record(asset.data, "PubChem").get("PropertyTable")
        rows = table.get("Properties") if isinstance(table, dict) else None
        if not isinstance(rows, list) or len(rows) != 1:
            raise BioError("Expected exactly one PubChem compound.")
        return _match(asset, rows[0], cid), asset

    return fetch(
        _slice([cid], 1, 1)[1],
        source=_SOURCE,
        citation=_CITATION,
        parse=parse,
        cache_dir=cache_dir,
        offline=offline,
    )


def _snapshot(
    name: str,
    page: int,
    size: int,
    index: Asset,
    records: Asset,
    exact: bool,
    by_formula: bool,
    by_smiles: bool = False,
) -> CompoundSearch:
    url = _index_url(name, page, size, exact, by_formula, by_smiles)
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
    found: dict[int, CompoundMatch] = {}
    for entry in rows:
        record = _match(records, entry, name)
        # PubChem fastformula matches elemental composition across charge states.
        composition = re.sub(r"[+-][0-9]*$", "", record.formula)
        if by_formula and molecular_formula(composition) != name:
            raise BioError(f"PubChem formula mismatch for CID {record.cid}.")
        if by_smiles and _structure(record.smiles) != _structure(name):
            raise BioError(
                f"Different PubChem structure for CID {record.cid}. Check stereo and protonation."
            )
        if record.cid in found or record.cid not in batch:
            raise BioError("Duplicate or unexpected PubChem CID in property response.")
        if INCHIKEY.fullmatch(name) and record.inchikey != name:
            raise BioError(f"PubChem InChIKey mismatch for CID {record.cid}.")
        found[record.cid] = record
    # Keep PubChem's page boundaries. Promote exact titles only within this page.
    ordered = [found[cid] for cid in batch]
    if not by_formula and not by_smiles:
        ordered.sort(key=lambda hit: (hit.title or "").casefold() != name.casefold())
    return CompoundSearch(
        name,
        exact,
        page,
        size,
        len(ids),
        tuple(ordered),
        index,
        records,
        by_formula,
        by_smiles,
    )


def verify_choice(ligand: Ligand) -> None:
    """Rebuild the selection before trusting it to create a geometry."""
    choice = ligand.search_choice
    if choice is None or len(ligand.assets) != 2:
        raise BioError("Missing PubChem search evidence.")
    records, index = ligand.assets
    results = _snapshot(
        choice.query,
        choice.page,
        choice.page_size,
        index,
        records,
        choice.exact,
        choice.by_formula,
        choice.by_smiles,
    )
    if results._selected(ligand.cid) != ligand:
        raise BioError("Changed PubChem selection or identity.")


def search(
    name: str | None,
    page: int,
    size: int,
    cache_dir: Path | str | None,
    offline: bool,
    exact: bool,
    formula: str | None = None,
    smiles: str | None = None,
) -> CompoundSearch:
    """Fetch only one bounded property page and reuse the CID list offline."""

    by_formula = formula is not None
    by_smiles = smiles is not None
    if sum(x is not None for x in (name, formula, smiles)) != 1:
        raise BioError("Provide one name, molecular formula or SMILES string.")
    query = molecular_formula(formula) if formula is not None else name
    if smiles is not None:
        query = smiles
    assert query is not None

    def parse_index(asset: Asset) -> tuple[Asset, list[int]]:
        return asset, _ids(asset)

    index, ids = fetch(
        _index_url(query, page, size, exact, by_formula, by_smiles),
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
        parse=lambda records: _snapshot(
            query, page, size, index, records, exact, by_formula, by_smiles
        ),
        cache_dir=cache_dir,
        offline=offline,
    )


def _receipt(page: CompoundSearch, hit: CompoundMatch) -> dict[str, object]:
    """Bind a displayed structure to both public responses, without local paths."""
    return dict(
        schema="kidepolku.compound.v1",
        mode=page.mode,
        query=page.query,
        page=page.page,
        page_size=page.page_size,
        index_sha256=page.index.sha256,
        records_sha256=page.records.sha256,
        cid=hit.cid,
        title=hit.title,
        iupac=hit.iupac_name,
        formula=hit.formula,
        charge=int(hit.charge.value),
        inchikey=hit.inchikey,
        smiles=hit.smiles,
    )


def restore_choice(path: Path, cache_dir: Path | str | None) -> Ligand:
    """Read data only. Reconstruct the trusted query and compare every field."""
    with path.open("rb") as stream:
        raw = stream.read(65537)
    if len(raw) > 65536:
        raise BioError("Oversized PubChem selection.")
    data = json_record(raw, "PubChem selection")
    query, mode, cid = data.get("query"), data.get("mode"), data.get("cid")
    if (
        data.get("schema") != "kidepolku.compound.v1"
        or not isinstance(query, str)
        or mode not in ("molecular formula", "word", "complete name", "SMILES", "InChIKey")
        or type(cid) is not int
        or type(data.get("charge")) is not int
        or type(data.get("page")) is not int
        or type(data.get("page_size")) is not int
    ):
        raise BioError("Invalid PubChem selection.")
    by_formula = mode == "molecular formula"
    page = Ligand.search(
        None if by_formula or mode == "SMILES" else query,
        smiles=query if mode == "SMILES" else None,
        formula=query if by_formula else None,
        page=data["page"],
        page_size=data["page_size"],
        exact=mode == "complete name",
        cache_dir=cache_dir,
        offline=True,
    )
    if not any(data == _receipt(page, hit) for hit in page.matches):
        raise BioError("Selection differs from the original cached PubChem page.")
    return page.choose(cid=cid)
