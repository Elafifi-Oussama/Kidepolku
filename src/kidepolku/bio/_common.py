"""Small validation primitives shared by the read-only database clients."""

import json
import re
from typing import Any


class BioError(ValueError):
    """Report a bad identifier, failed retrieval or unusable public record."""


# https://www.uniprot.org/help/accession_numbers (canonical accessions only).
ACCESSION = r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})"


def accession(text: str) -> str:
    """Accept an exact six- or ten-character canonical UniProt accession."""
    if isinstance(text, str) and text.isascii() and re.fullmatch(ACCESSION, text.upper()):
        return text.upper()
    raise BioError(
        "Use a canonical UniProt accession such as P0CG48, without an isoform suffix."
    )


def json_record(data: bytes, source: str) -> dict[str, Any]:
    """Decode a JSON object and report invalid response formats at the source."""
    try:
        record = json.loads(data)
    except (ValueError, RecursionError) as exc:
        raise BioError(f"Invalid JSON from {source}.") from exc
    if not isinstance(record, dict):
        raise BioError(f"Expected a JSON object from {source}.")
    return record
