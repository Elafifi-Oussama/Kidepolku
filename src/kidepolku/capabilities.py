"""Read-only local candidate evidence without provider imports or submissions."""

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Capability:
    """One bounded test claim. A tested profile is not an environment probe."""

    name: str
    status: str
    limit: str
    methods: tuple[str, ...]
    providers: dict[str, str]
    evidence: dict[str, str]
    tested_head: str
    manifest_sha256: str


def capability(name: str) -> Capability:
    """Read one packaged candidate profile without granting execution rights."""
    raw = (Path(__file__).parent / "data" / "candidate.json").read_bytes()
    data = json.loads(raw)
    if data["submission"] is not False or data["release"] is not False:
        raise ValueError("This reader supports offline candidate evidence only.")
    if name not in data["profiles"]:
        raise ValueError(
            "Unregistered profile. Choose one of " + ", ".join(sorted(data["profiles"]))
        )
    row = data["profiles"][name]
    return Capability(
        name,
        row["status"],
        row["limit"],
        tuple(row["methods"]),
        {key: data["versions"][key] for key in row["providers"]},
        row["evidence"],
        data["tested_head"],
        hashlib.sha256(raw).hexdigest(),
    )
