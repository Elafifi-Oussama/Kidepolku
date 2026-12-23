"""Explicit, reversible alternate locations in one deposited PDB asymmetric unit."""

from __future__ import annotations

import math
import re
from collections.abc import Mapping
from dataclasses import dataclass, field
from hashlib import sha256
from pathlib import Path

from ..units import Quantity, angstrom, nm
from ._common import BioError


@dataclass(frozen=True)
class PDBSite:
    """One ATOM or HETATM row. Positions are in nm and isotropic B in nm²."""

    residue: str
    residue_name: str
    atom_name: str
    altloc: str
    occupancy: float
    b_factor: Quantity
    position: tuple[Quantity, Quantity, Quantity]
    _record: bytes = field(repr=False)


def _number(text: str, name: str) -> float:
    # PDB fixed-width decimal fields. Reject blanks, NaN and infinity.
    if not re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)", text.strip()):
        raise BioError(f"Missing or invalid PDB {name}.")
    return float(text)


def _site(record: bytes) -> PDBSite:
    # wwPDB format 3.3, ATOM/HETATM columns 13–66. Serial numbers do not
    # distinguish two copies of the same chemical site.
    try:
        row = record.decode("ascii").rstrip("\r\n")
    except UnicodeDecodeError as exc:
        raise BioError("Expected ASCII PDB atom records.") from exc
    if not row.startswith(("ATOM  ", "HETATM")) or len(row) < 54 or not row.isprintable():
        raise BioError("Missing or invalid fixed-width PDB coordinates.")
    atom, label, name = row[12:16].strip(), row[16].strip(), row[17:20].strip()
    chain, number, insertion = row[21].strip(), row[22:26].strip(), row[26].strip()
    if not atom or not name or not re.fullmatch(r"-?[0-9]+", number):
        raise BioError("Missing or invalid PDB atom or residue identity.")
    if label and not label.isalnum():
        raise BioError("Expected a single alphanumeric PDB altloc label.")
    residue = f"{chain}:{int(number)}" + (f":{insertion}" if insertion else "")
    x, y, z = (
        (_number(row[i : i + 8], "coordinate") * angstrom).to(nm) for i in (30, 38, 46)
    )
    occupancy = _number(row[54:60], "occupancy")
    if not 0 <= occupancy <= 1:
        raise BioError(f"Occupancy outside [0, 1] for {residue} {atom}.")
    b = (_number(row[60:66], "B-factor") * angstrom**2).to(nm**2)
    return PDBSite(residue, name, atom, label, occupancy, b, (x, y, z), record)


def _validate(sites: tuple[PDBSite, ...]) -> None:
    names: dict[str, str] = {}
    groups: dict[tuple[str, str], dict[str, float]] = {}
    for site in sites:
        key = site.residue
        if names.setdefault(key, site.residue_name) != site.residue_name:
            raise BioError(f"Conflicting residue names at {key}.")
        group = groups.setdefault((key, site.atom_name), {})
        if site.altloc in group or (group and (not site.altloc or "" in group)):
            raise BioError(f"Duplicate atom identity at {key} {site.atom_name}.")
        group[site.altloc] = site.occupancy

    expected: dict[str, set[str]] = {}
    for (residue, atom), variants in groups.items():
        if "" in variants:
            continue  # Common atoms belong to every choice.
        if math.fsum(variants.values()) > 1:
            raise BioError(f"Occupancy sum exceeds one for {residue} {atom}.")
        labels = set(variants)
        if expected.setdefault(residue, labels) != labels:
            raise BioError(f"Inconsistent altloc labels within residue {residue}.")


def _records(sites: tuple[PDBSite, ...]) -> bytes:
    return b"".join(site._record for site in sites)


@dataclass(frozen=True)
class PDBStructure:
    """An ordered snapshot of deposited sites, without assembly expansion or repairs."""

    sites: tuple[PDBSite, ...]
    source_sha256: str

    def __post_init__(self) -> None:
        if not self.sites:
            raise BioError("No PDB ATOM or HETATM records found.")
        if not re.fullmatch(r"[a-f0-9]{64}", self.source_sha256):
            raise BioError("Invalid source SHA-256.")
        _validate(self.sites)

    @classmethod
    def open(
        cls,
        path: str | Path,
        *,
        assembly: str = "asymmetric_unit",
        symmetry_mates: bool = False,
    ) -> PDBStructure:
        """Read one legacy PDB coordinate model in the supplied asymmetric unit."""
        if assembly != "asymmetric_unit" or symmetry_mates is not False:
            raise BioError(
                "Single asymmetric unit only. Biological assembly generation and "
                "symmetry mates are unsupported."
            )
        return cls.from_bytes(Path(path).read_bytes())

    @classmethod
    def from_bytes(cls, data: bytes) -> PDBStructure:
        """Read an in-memory single-model PDB asymmetric unit without a server path."""
        sites: list[PDBSite] = []
        model = False
        ended = False
        for line in data.splitlines(keepends=True):
            tag = line[:6].strip()
            if tag == b"MODEL":
                if sites or model or ended:
                    raise BioError(
                        "Only one PDB model in one asymmetric unit is supported."
                    )
                model = True
            elif tag in (b"ENDMDL", b"END"):
                ended = True
            elif tag in (b"ATOM", b"HETATM"):
                if ended:
                    raise BioError("Unexpected atom records after the PDB model ended.")
                sites.append(_site(line))
        return cls(tuple(sites), sha256(data).hexdigest())

    @property
    def alternates(self) -> tuple[PDBSite, ...]:
        """Return every labelled site in file order, including lower occupancies."""
        return tuple(site for site in self.sites if site.altloc)

    def choose_altloc(self, choice: str | Mapping[str, str]) -> AltlocSelection:
        """Pick one label everywhere or supply all chain:number[:insertion] choices."""
        options: dict[str, set[str]] = {}
        for site in self.alternates:
            options.setdefault(site.residue, set()).add(site.altloc)
        if not options:
            raise BioError("No labelled alternate sites to choose.")
        if isinstance(choice, str):
            labels = dict.fromkeys(options, choice)
        elif isinstance(choice, Mapping) and choice.keys() == options.keys():
            labels = dict(choice)
        else:
            raise BioError(
                f"Specify exactly one label for each residue in {list(options)}."
            )
        for residue, allowed in options.items():
            label = labels[residue]
            if not isinstance(label, str) or label not in allowed:
                raise BioError(f"Choose an altloc for {residue} from {sorted(allowed)}.")

        kept = []
        removed = []
        for index, site in enumerate(self.sites):
            if not site.altloc or labels[site.residue] == site.altloc:
                kept.append(site)
            else:
                removed.append((index, site))
        return AltlocSelection(
            tuple(kept),
            tuple(removed),
            tuple(labels.items()),
            self.source_sha256,
            sha256(_records(self.sites)).hexdigest(),
        )


@dataclass(frozen=True)
class AltlocSelection:
    """Selected sites plus a sparse, lossless map of the discarded alternatives."""

    sites: tuple[PDBSite, ...]
    _discarded: tuple[tuple[int, PDBSite], ...]
    _choices: tuple[tuple[str, str], ...]
    _source_hash: str
    _atom_hash: str

    @property
    def records(self) -> bytes:
        """Selected ATOM/HETATM bytes, with original labels and line endings."""
        return _records(self.sites)

    @property
    def provenance(self) -> dict[str, object]:
        """Return a JSON-ready selection map with zero-based atom record indices."""
        return {
            "assembly": "asymmetric_unit",
            "source_sha256": self._source_hash,
            "atom_records_sha256": self._atom_hash,
            "selected_sha256": sha256(self.records).hexdigest(),
            "choices": dict(self._choices),
            "discarded": [
                {
                    "index": index,
                    "residue": site.residue,
                    "atom": site.atom_name,
                    "altloc": site.altloc,
                    "record": site._record.decode("ascii"),
                }
                for index, site in self._discarded
            ],
        }


def restore_atom_records(selected: bytes, provenance: Mapping[str, object]) -> bytes:
    """Interleave discarded records and verify the original atom stream without the PDB."""
    if sha256(selected).hexdigest() != provenance.get("selected_sha256"):
        raise BioError("Selected PDB records do not match the selection map.")
    discarded = provenance.get("discarded")
    choices = provenance.get("choices")
    source_hash = provenance.get("source_sha256")
    if (
        not isinstance(discarded, list)
        or not isinstance(choices, dict)
        or not isinstance(source_hash, str)
    ):
        raise BioError("Invalid PDB selection map.")
    rows = selected.splitlines(keepends=True)
    total = len(rows) + len(discarded)
    removed: dict[int, bytes] = {}
    for entry in discarded:
        if not isinstance(entry, dict):
            raise BioError("Invalid discarded record.")
        index, record = entry.get("index"), entry.get("record")
        if type(index) is not int or not 0 <= index < total or index in removed:
            raise BioError("Invalid discarded record index.")
        if not isinstance(record, str) or not record.isascii():
            raise BioError("Invalid discarded PDB record.")
        removed[index] = record.encode("ascii")
    kept = iter(rows)
    original = tuple(removed[i] if i in removed else next(kept) for i in range(total))
    data = b"".join(original)
    if sha256(data).hexdigest() != provenance.get("atom_records_sha256"):
        raise BioError("Reconstructed PDB atom records failed the hash check.")
    # Check the decision metadata as well as the raw bytes.
    structure = PDBStructure(tuple(_site(line) for line in original), source_hash)
    if structure.choose_altloc(choices).provenance != provenance:
        raise BioError("Inconsistent PDB selection map.")
    return data
