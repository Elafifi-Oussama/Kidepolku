"""Inspect a legacy PDB entry or one AlphaFold DB monomer without preparing it."""

from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from statistics import fmean

from ..units import Quantity, angstrom
from ._cache import Asset, fetch
from ._common import BioError, accession

_REVIEW = (
    "Not simulation-ready. Review assembly, gaps, alternate positions, protonation, "
    "ligands and force-field coverage before modelling."
)
_AF_CITATION = (
    "AlphaFold Protein Structure Database, Google DeepMind and EMBL-EBI, CC BY 4.0. "
    "Varadi et al. https://doi.org/10.1093/nar/gkad1011 and "
    "Jumper et al. https://doi.org/10.1038/s41586-021-03819-2"
)


@dataclass(frozen=True)
class ProteinInspection:
    """Deposited ATOM chains, reported resolution and REMARK 465 rows if available."""

    identifier: str
    chains: tuple[str, ...]
    resolution: Quantity | None
    missing_residues: tuple[str, ...] | None
    warnings: tuple[str, ...]


@dataclass(frozen=True)
class Protein:
    """A read-only inspection with source files and optional per-residue pLDDT."""

    assets: tuple[Asset, ...]
    _inspection: ProteinInspection
    plddt: tuple[float, ...] | None = field(default=None, repr=False)

    def inspect(self) -> ProteinInspection:
        """Return basic checks. None for missing residues means unknown completeness."""
        return self._inspection

    @property
    def confidence(self) -> float | None:
        """Mean AlphaFold C-alpha pLDDT on the 0–100 scale, or None for RCSB."""
        return fmean(self.plddt) if self.plddt else None

    @property
    def path(self) -> Path:
        """Return the local PDB file. AlphaFold assets also include the API response."""
        return self.assets[-1].path

    @classmethod
    def from_rcsb(
        cls, identifier: str, *, cache_dir: Path | str | None = None, offline: bool = False
    ) -> Protein:
        """Inspect a four-character PDB ID with a legacy PDB-format download."""
        if not isinstance(identifier, str) or not re.fullmatch(
            r"[1-9][A-Za-z0-9]{3}", identifier
        ):
            raise BioError("Use a four-character RCSB PDB ID such as 1UBQ.")
        code = identifier.upper()
        return fetch(
            f"https://files.rcsb.org/download/{code}.pdb",
            source="RCSB PDB",
            citation=f"wwPDB entry {code}, https://doi.org/10.2210/pdb{code}/pdb",
            cache_dir=cache_dir,
            offline=offline,
            parse=lambda asset: cls._rcsb(asset, code),
        )

    @classmethod
    def _rcsb(cls, asset: Asset, code: str) -> Protein:
        lines, chains, _ = _read_pdb(asset)
        if lines[0][62:66].upper() != code:
            raise BioError(f"Expected PDB entry {code}. Check the downloaded HEADER.")
        resolution = None
        missing = []
        for line in lines:
            if line.startswith("REMARK   2 RESOLUTION."):
                match = re.fullmatch(r"\s*([0-9]+(?:\.[0-9]+)?) ANGSTROMS\.\s*", line[22:])
                if match and 0 < float(match[1]) < math.inf:
                    resolution = float(match[1]) * angstrom
            # Keep deposited labels, including insertion codes and any model number.
            if line.startswith("REMARK 465") and re.fullmatch(
                r"[ ]*[0-9]* [A-Z0-9]{1,3} [a-zA-Z0-9 ] +-?[0-9]+[A-Za-z]?",
                line[10:].rstrip(),
            ):
                missing.append(line[10:].strip())
        notes = [
            "Review the reported missing residues in REMARK 465."
            if missing
            else "No missing-residue rows identified. Completeness is unknown."
        ]
        if resolution is None:
            notes.append("Resolution not reported or not applicable.")
        inspection = ProteinInspection(
            code, chains, resolution, tuple(missing) or None, (*notes, _REVIEW)
        )
        return cls((asset,), inspection)

    @classmethod
    def from_alphafold(
        cls, identifier: str, *, cache_dir: Path | str | None = None, offline: bool = False
    ) -> Protein:
        """Fetch a single canonical monomer and inspect local predicted confidence."""
        code = accession(identifier)
        metadata, (url, version, length) = fetch(
            f"https://alphafold.ebi.ac.uk/api/prediction/{code}",
            source="AlphaFold DB",
            citation=_AF_CITATION,
            cache_dir=cache_dir,
            offline=offline,
            parse=lambda asset: (asset, _model(asset, code)),
        )
        return fetch(
            url,
            source="AlphaFold DB",
            citation=_AF_CITATION,
            version=str(version),
            cache_dir=cache_dir,
            offline=offline,
            parse=lambda asset: cls._prediction(metadata, asset, code, length),
        )

    @classmethod
    def _prediction(cls, metadata: Asset, asset: Asset, code: str, length: int) -> Protein:
        lines, chains, alpha = _read_pdb(asset)
        if not any(
            line.startswith(("DBREF ", "DBREF2")) and code in line.split() for line in lines
        ):
            raise BioError(f"Missing AlphaFold PDB cross-reference for {code}.")
        if (
            len(chains) != 1
            or len(alpha) != length
            or any(a[22:27].strip() != str(i) for i, a in enumerate(alpha, 1))
        ):
            raise BioError("AlphaFold C-alpha coverage differs from the monomer metadata.")
        # AlphaFold repurposes the B-factor column. A single CA per residue
        # weights residues equally even when they have different atom counts.
        try:
            scores = tuple(float(atom[60:66]) for atom in alpha)
        except ValueError as exc:
            raise BioError(
                "Expected numeric AlphaFold pLDDT in PDB B-factor fields."
            ) from exc
        if not all(0 <= score <= 100 for score in scores):
            raise BioError("AlphaFold pLDDT must be finite and between 0 and 100.")
        notes = (
            "Predicted coordinates. Review individual pLDDT scores. Local confidence "
            "does not establish the relative orientation of domains.",
            _REVIEW,
        )
        return cls(
            (metadata, asset), ProteinInspection(code, chains, None, None, notes), scores
        )


def _model(metadata: Asset, code: str) -> tuple[str, int, int]:
    try:
        records = json.loads(metadata.data)
    except (ValueError, RecursionError) as exc:
        raise BioError("Expected AlphaFold DB prediction metadata in JSON.") from exc
    if (
        not isinstance(records, list)
        or len(records) != 1
        or not isinstance(records[0], dict)
    ):
        raise BioError("Expected one AlphaFold monomer. Fragment sets are unsupported.")
    record = records[0]
    entry = f"AF-{code}-F1"
    if (
        record.get("uniprotAccession") != code
        or record.get("entryId") != entry
        or record.get("isComplex") is not False
        or record.get("isUniProt") is not True
        or record.get("providerId") != "GDM"
        or record.get("entityType") != "protein"
    ):
        raise BioError(f"Expected the canonical AlphaFold monomer {entry}.")
    version = record.get("latestVersion")
    if type(version) is not int or not 1 <= version <= 9999:
        raise BioError("Invalid AlphaFold model version.")
    # Construct the URL locally and reject schema drift or untrusted destinations.
    url = f"https://alphafold.ebi.ac.uk/files/{entry}-model_v{version}.pdb"
    if record.get("pdbUrl") != url:
        raise BioError("Expected the canonical AlphaFold DB PDB URL for this model.")
    end = record.get("uniprotEnd")
    if (
        type(record.get("uniprotStart")) is not int
        or record.get("uniprotStart") != 1
        or type(end) is not int
        or not 1 <= end <= 9999
        or (
            record.get("uniprotSequence") is not None
            and (
                not isinstance(record["uniprotSequence"], str)
                or len(record["uniprotSequence"]) != end
            )
        )
    ):
        raise BioError("Invalid AlphaFold monomer residue range.")
    return url, version, end


def _read_pdb(asset: Asset) -> tuple[list[str], tuple[str, ...], list[str]]:
    try:
        lines = asset.data.decode("ascii").rstrip().splitlines()
    except UnicodeError as exc:
        raise BioError("Expected a text PDB file.") from exc
    if not lines or not lines[0].startswith("HEADER") or lines[-1] != "END":
        raise BioError("Expected a complete PDB file with HEADER and END records.")
    chains = set()
    alpha = []
    for line in lines:
        if not line.startswith("ATOM  "):
            continue
        try:
            xyz = [float(line[start : start + 8]) for start in (30, 38, 46)]
        except ValueError as exc:
            raise BioError("Malformed PDB ATOM coordinates.") from exc
        if not all(math.isfinite(x) for x in xyz):
            raise BioError("Nonfinite PDB ATOM coordinates.")
        chains.add(line[21])
        if line[12:16].strip() == "CA":
            alpha.append(line)
    if not alpha:
        raise BioError("Expected protein C-alpha ATOM records in a legacy PDB file.")
    return lines, tuple(sorted(chains)), alpha
