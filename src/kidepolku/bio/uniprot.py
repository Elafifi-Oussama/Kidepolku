"""UniProtKB identity, sequence and links to experimental structures."""

import re
from dataclasses import dataclass, field
from pathlib import Path

from ._cache import Asset, fetch
from ._common import BioError, accession, json_record


@dataclass(frozen=True)
class UniProt:
    """One canonical sequence and its database cross-references, without alignment."""

    accession: str
    name: str
    sequence: str = field(repr=False)
    pdb_ids: tuple[str, ...]
    assets: tuple[Asset, ...]

    @classmethod
    def fetch(
        cls, identifier: str, *, cache_dir: Path | str | None = None, offline: bool = False
    ) -> "UniProt":
        """Read a canonical accession. A PDB link does not imply full residue coverage."""
        code = accession(identifier)
        return fetch(
            f"https://rest.uniprot.org/uniprotkb/{code}.json",
            source="UniProtKB",
            citation=f"The UniProt Consortium, UniProtKB {code}, https://www.uniprot.org/uniprotkb/{code}/entry (CC BY 4.0)",
            cache_dir=cache_dir,
            offline=offline,
            parse=lambda asset: cls._parse(asset, code),
        )

    @classmethod
    def _parse(cls, asset: Asset, code: str) -> "UniProt":
        record = json_record(asset.data, "UniProtKB")
        if record.get("primaryAccession") != code:
            raise BioError("UniProtKB did not return the requested primary accession.")
        sequence = record.get("sequence")
        if not isinstance(sequence, dict):
            raise BioError("Missing UniProtKB sequence.")
        residues, length = sequence.get("value"), sequence.get("length")
        if (
            not isinstance(residues, str)
            or not re.fullmatch("[A-Z]+", residues)
            or type(length) is not int
            or len(residues) != length
        ):
            raise BioError("Invalid UniProtKB sequence or length mismatch.")
        name = record.get("uniProtkbId")
        description = record.get("proteinDescription")
        if isinstance(description, dict):
            recommended = description.get("recommendedName")
            if isinstance(recommended, dict) and isinstance(
                recommended.get("fullName"), dict
            ):
                name = recommended["fullName"].get("value", name)
        if not isinstance(name, str) or not name.strip() or not name.isprintable():
            raise BioError("Missing UniProtKB protein or entry name.")
        references = record.get("uniProtKBCrossReferences", [])
        if not isinstance(references, list):
            raise BioError("Invalid UniProtKB cross-references.")
        pdb = []
        for ref in references:
            if not isinstance(ref, dict):
                raise BioError("Invalid UniProtKB cross-reference.")
            if ref.get("database") == "PDB":
                value = ref.get("id")
                if not isinstance(value, str) or not re.fullmatch(
                    r"[0-9][a-zA-Z0-9]{3}|pdb_[a-zA-Z0-9]{8}", value
                ):
                    raise BioError("Invalid UniProtKB PDB cross-reference.")
                pdb.append(value)
        return cls(code, name, residues, tuple(dict.fromkeys(pdb)), (asset,))
