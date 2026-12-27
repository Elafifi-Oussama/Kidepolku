"""Public record discovery for Studio. Only a selected accession loads a full record."""

from __future__ import annotations

import hashlib
import re
from importlib import import_module
from pathlib import Path
from urllib.parse import parse_qs, quote, urlsplit

from ..bio import Protein, UniProt, _cache
from ..bio._common import ACCESSION, BioError, accession, json_record
from ..bio._formula import _SUBSCRIPTS, molecular_formula
from ..bio.search import INCHIKEY
from ..units import nm
from ._science import Data, _integer

_UNIPROT = "https://rest.uniprot.org/uniprotkb/search"
_PDBE = "https://www.ebi.ac.uk/pdbe/search/pdb/select"
_CURSOR = r"[A-Za-z0-9_-]{1,256}"
_PDB = r"[1-9][A-Za-z0-9]{3}"
# The atoms, bonds and ring numbers of SMILES. No other text can be a structure.
_SMILES = re.compile(
    r"(?:Cl|Br|[BCNOPSFI]|[bcnops]|\[[^\[\] ]{1,40}\]|[-=#$:/\\.()]|%[0-9]{2}|[0-9])+"
)
# Small molecules that are better known by their formula than by the same SMILES.
_GASES = ("CO", "NO", "COS")


def _text(value: object, label: str) -> str:
    if not isinstance(value, str) or not value.strip() or not value.isprintable():
        raise BioError(f"Missing or invalid {label} in database record.")
    return value


def _peptides(record: Data, length: int) -> list[Data]:
    """Keep deposited one-based inclusive boundaries. Do not invent uncertain sites."""
    features = record.get("features", [])
    if not isinstance(features, list):
        raise BioError("Invalid UniProt feature list.")
    rows = []
    for feature in features:
        if not isinstance(feature, dict):
            raise BioError("Invalid UniProt feature.")
        if feature.get("type") != "Peptide":
            continue
        label = _text(feature.get("description") or "Unnamed peptide", "peptide name")
        location = feature.get("location")
        if not isinstance(location, dict):
            raise BioError("Missing peptide location.")
        first, last = location.get("start"), location.get("end")
        if not isinstance(first, dict) or not isinstance(last, dict):
            raise BioError("Invalid peptide boundaries.")
        exact = first.get("modifier") == last.get("modifier") == "EXACT"
        start = end = None
        if exact:
            start = _integer(first.get("value"), 1, length, "Peptide start")
            end = _integer(last.get("value"), start, length, "Peptide end")
        rows.append(dict(name=label, start=start, end=end, id=feature.get("featureId")))
    return rows


def _protein_row(record: Data, query: str, peptides: bool) -> Data:
    code = accession(record["primaryAccession"])
    length = _integer(record["sequence"]["length"], 1, 10000000, "Chain length")
    desc = record.get("proteinDescription", {})
    name = desc.get("recommendedName", {}).get("fullName", {}).get("value")
    if not name and desc.get("submissionNames"):
        name = desc["submissionNames"][0]["fullName"]["value"]
    name = _text(name or record.get("uniProtkbId"), "protein name")
    species = _text(record["organism"]["scientificName"], "organism")
    features = _peptides(record, length) if peptides else []
    term = query.casefold()
    features.sort(
        key=lambda f: (
            f["name"].casefold() != term,
            not f["name"].casefold().startswith(term),
            term not in f["name"].casefold(),
        )
    )
    return dict(
        id=code,
        title=name,
        species=species,
        length=length,
        peptides=features,
        reviewed=record["entryType"] == "UniProtKB reviewed (Swiss-Prot)",
    )


def _next_cursor(link: str) -> str | None:
    if not link:
        return None
    # Extract a bounded token only. Never follow a server-supplied URL.
    match = re.fullmatch(r'<([^<>]+)>;\s*rel="next"', link)
    if match and match[1].startswith(_UNIPROT + "?"):
        cursors = parse_qs(urlsplit(match[1]).query).get("cursor", [])
        if len(cursors) == 1 and re.fullmatch(_CURSOR, cursors[0]):
            return cursors[0]
    raise BioError("Invalid UniProt pagination link.")


def _uniprot(query: str, peptides: bool, cursor: object) -> Data:
    if re.fullmatch(ACCESSION, query.upper()):
        expression = f"accession:{query.upper()}"
        if peptides:
            expression += " AND ft_peptide:*"
    elif peptides:
        expression = f'ft_peptide:"{query}"' if " " in query else f"ft_peptide:{query}*"
    else:
        expression = " ".join(word + "*" for word in query.split())
    url = f"{_UNIPROT}?query={quote(expression, safe='')}&format=json&size=8&fields={_cache.UNIPROT_FIELDS}"
    if cursor is not None:
        if not isinstance(cursor, str) or not re.fullmatch(_CURSOR, cursor):
            raise BioError("Invalid UniProt page token.")
        url += f"&cursor={cursor}"
    headers: dict[str, str] = {}
    raw, release = _cache._download(url, pagination=headers)
    results = json_record(raw, "UniProtKB")["results"]
    if not isinstance(results, list) or len(results) > 8:
        raise BioError("Invalid UniProt search results.")
    rows = [_protein_row(row, query, peptides) for row in results]
    total = int(headers["X-Total-Results"])
    if (
        total < len(rows)
        or len({row["id"] for row in rows}) != len(rows)
        or (
            re.fullmatch(ACCESSION, query.upper())
            and any(row["id"] != query.upper() for row in rows)
        )
    ):
        raise BioError("Inconsistent UniProt result count or duplicate accession.")
    return dict(
        rows=rows,
        total=total,
        next=_next_cursor(headers["Link"]),
        release=release,
        sha256=hashlib.sha256(raw).hexdigest(),
        url=url,
    )


def _structures(query: str, page: int) -> Data:
    code = re.fullmatch(_PDB, query)
    term = "pdb_id:" + query.lower() if code else f'"{query}"'
    start = (page - 1) * 8
    url = (
        f"{_PDBE}?q={quote(term, safe='')}&fl={_cache.PDB_FIELDS}&rows=8&wt=json"
        f"&group=true&group.field=pdb_id&group.ngroups=true&start={start}"
    )
    raw, _ = _cache._download(url)
    result = json_record(raw, "PDBe")["grouped"]["pdb_id"]
    total = _integer(result["ngroups"], 0, 100000000, "PDB count")
    rows: list[Data] = []
    groups = result["groups"]
    if not isinstance(groups, list) or len(groups) > 8 or total < len(groups):
        raise BioError("Invalid PDBe result page.")
    for group in groups:
        record = group["doclist"]["docs"][0]
        identifier = _text(record["pdb_id"], "PDB ID").upper()
        if (
            not re.fullmatch(_PDB, identifier)
            or identifier != group["groupValue"].upper()
            or (code and identifier != query.upper())
            or any(r["id"] == identifier for r in rows)
        ):
            raise BioError("Inconsistent PDBe identifier.")
        methods = record.get("experimental_method", [])
        if not isinstance(methods, list):
            raise BioError("Invalid PDBe method.")
        rows.append(
            dict(
                id=identifier,
                title=_text(record["title"], "PDB title"),
                method=", ".join(_text(m, "method") for m in methods),
            )
        )
    return dict(
        rows=rows,
        total=total,
        next=page + 1 if rows and start + len(rows) < total else None,
        url=url,
        sha256=hashlib.sha256(raw).hexdigest(),
    )


def identify(data: Data) -> Data:
    """Tell what a query looks like, so one search field is enough. Works offline.

    also lists other meanings that the same text can have, the more likely one first.
    """
    query = data.get("query")
    if (
        set(data) != {"query"}
        or not isinstance(query, str)
        or not 0 < len(query) <= 2000
        or not query.replace("\t", " ").isprintable()
        or not query.strip()
    ):
        raise BioError("Write one name, formula, SMILES, InChIKey, PDB or UniProt ID.")
    text = " ".join(query.split())

    def found(kind: str, normal: str, *also: str) -> Data:
        return dict(kind=kind, query=normal, also=list(also))

    upper = text.upper()
    if INCHIKEY.fullmatch(upper):
        return found("inchikey", upper)
    if model := re.fullmatch(rf"AF-({ACCESSION})-F[0-9]+(?:-MODEL_V[0-9]+)?", upper):
        return found("uniprot", model[1])
    if named := re.fullmatch(rf"PDB[ :_]*(?:0000)?({_PDB})", upper):
        return found("pdb", named[1])
    if re.fullmatch(_PDB, text):
        return found("pdb", upper, "name")
    formula = _is_formula(text)
    plain = text.translate(_SUBSCRIPTS)
    if re.fullmatch(ACCESSION, upper):
        # C9H8O4 is aspirin and has the shape of an accession.
        if formula and text.startswith("C"):
            return found("formula", plain, "uniprot")
        return found("uniprot", upper, *(["formula"] if formula else []))
    smiles = _is_smiles(text)
    # Capital letters alone can also be an abbreviation, such as HIV.
    word = ["name"] if re.fullmatch("[A-Z]{3,}", text) else []
    if formula and smiles:
        if text in _GASES:
            return found("formula", plain, "smiles")
        return found("smiles", text, "formula", *word)
    if formula:
        return found("formula", plain, *word)
    if smiles:
        return found("smiles", text, *word)
    if re.search(r"[=#@\\]", text) and _SMILES.fullmatch(text):
        raise BioError(
            "This looks like SMILES but is not a complete structure. Check the brackets and "
            "ring numbers."
        )
    return found("name", text)


def _is_formula(text: str) -> bool:
    try:
        molecular_formula(text)
    except BioError:
        return False
    return True


def _is_smiles(text: str) -> bool:
    """Read the text as a structure. Without RDKit its characters have to be enough."""
    if not _SMILES.fullmatch(text):
        return False
    try:
        chem = import_module("rdkit.Chem")
        base = import_module("rdkit.rdBase")
    except ImportError:
        return bool(
            re.search(r"[=#@\[(]|[cnos][0-9]", text) or re.fullmatch("[CNO]+", text)
        )
    # Most names fail here. That is no error, so keep it out of the terminal.
    with base.BlockLogs():
        mol = chem.MolFromSmiles(text)
    return mol is not None and bool(mol.GetNumAtoms())


def discover(data: Data, offline: bool) -> Data:
    """Search one live source per call so one busy service cannot hide another."""
    if offline:
        raise BioError("Online discovery is disabled in offline sessions.")
    query, scope = data.get("query"), data.get("scope")
    if not isinstance(query, str) or not re.fullmatch(
        r"[A-Za-z0-9][A-Za-z0-9. -]{0,63}", query
    ):
        raise BioError(
            "Use a public name or ID with letters, digits, spaces, dots or hyphens."
        )
    query = " ".join(query.split())
    try:
        if scope == "structures":
            return _structures(query, _integer(data.get("page", 1), 1, 10000000, "Page"))
        if scope in ("proteins", "peptides"):
            return _uniprot(query, scope == "peptides", data.get("cursor"))
    except BioError:
        raise
    except (KeyError, AttributeError, IndexError, TypeError, ValueError) as exc:
        raise BioError(
            "Incomplete database response. Check the query or try later."
        ) from exc
    raise BioError("Choose proteins, peptides or structures.")


def _evidence(asset: _cache.Asset) -> Data:
    return dict(
        source=asset.source,
        url=asset.url,
        sha256=asset.sha256,
        fetched_at=asset.fetched_at,
        version=asset.version,
        citation=asset.citation,
    )


def inspect_record(data: Data, cache: Path | None, offline: bool) -> Data:
    """Resolve the selected database ID again through a checked provider."""
    kind, identifier = data.get("kind"), data.get("id")
    if not isinstance(identifier, str):
        raise BioError("Choose a database identifier.")
    if kind == "uniprot":
        item = UniProt.fetch(identifier, cache_dir=cache, offline=offline)
        raw = json_record(item.assets[0].data, "UniProtKB")
        organism = raw.get("organism")
        if not isinstance(organism, dict):
            raise BioError("Missing organism for this accession.")
        return dict(
            id=item.accession,
            title=item.name,
            sequence=item.sequence,
            species=_text(organism.get("scientificName"), "organism"),
            peptides=_peptides(raw, len(item.sequence)),
            pdb=list(item.pdb_ids),
            evidence=[_evidence(asset) for asset in item.assets],
        )
    if kind not in ("pdb", "alphafold"):
        raise BioError("Choose a PDB, AlphaFold or UniProt record.")
    reader = Protein.from_rcsb if kind == "pdb" else Protein.from_alphafold
    protein = reader(identifier, cache_dir=cache, offline=offline)
    info = protein.inspect()
    return dict(
        id=info.identifier,
        kind=kind,
        chains=info.chains,
        warnings=info.warnings,
        resolution_nm=info.resolution.to(nm).value if info.resolution else None,
        confidence=protein.confidence,
        pdb_text=protein.assets[-1].data.decode("ascii"),
        evidence=[_evidence(asset) for asset in protein.assets],
    )
