"""Offline screening before OpenMM modifies an experimental structure."""

import hashlib
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku._prepare_protein import prepare, validate_source
from kidepolku.bio import Asset, Protein


def _record() -> bytes:
    # Synthetic chain for record-level checks only. It has no realistic geometry.
    lines = [f"{'HEADER':62}1UBQ"]
    for i in range(6):
        lines.append(
            f"SEQRES {i + 1:3} A   76  " + " ".join(["ALA"] * min(13, 76 - i * 13))
        )
    for i in range(1, 77):
        lines.append(
            f"ATOM  {i:5}  CA  ALA A{i:4}    "
            "   1.000   2.000   3.000  1.00 90.00           C"
        )
    lines.append(
        "HETATM   77  O   HOH A  77       1.000   2.000   3.000  1.00 90.00           O"
    )
    lines.append("END")
    return "\n".join(lines).encode()


def _protein(data: bytes) -> Protein:
    asset = Asset(
        path=Path("unused.pdb"),
        source="RCSB PDB",
        url="https://files.rcsb.org/download/1UBQ.pdb",
        fetched_at="2026-12-20T00:00:00+00:00",
        version=None,
        citation="Synthetic offline fixture",
        sha256=hashlib.sha256(data).hexdigest(),
        data=data,
    )
    return Protein._rcsb(asset, "1UBQ")


def test_complete_record_uses_verified_bytes_without_loading_engine() -> None:
    with patch("kidepolku._prepare_protein.import_module") as loader:
        validate_source(_protein(_record()))
    loader.assert_not_called()


@pytest.mark.parametrize(
    ("old", "new", "error"),
    [
        (b"HOH", b"SO4", "heterogen"),
        (b"CA  ALA", b"CA BALA", "alternate"),
        (b"ALA A   1", b"ALA B   1", "chain"),
        (b"ALA A   1", b"ALA A   2", "duplicate"),
        (b"CA  ALA", b"CB  ALA", "coverage"),
        (b"ALA A   1", b"GLY A   1", "coverage"),
        (b"ATOM  ", b"TER   \nATOM  ", "chain break"),
        (b"SEQRES", b"MODEL ", "models"),
        (b"  1.00 ", b"  0.00 ", "occupancy"),
        (b"           C", b"           H", "hydrogens"),
        (b"SEQRES", b"REMARK 465     VAL A     3\nSEQRES", "missing residues"),
    ],
)
def test_incompatible_source_stops_before_writing(
    old: bytes, new: bytes, error: str, tmp_path: Path
) -> None:
    protein = _protein(_record().replace(old, new, 1))
    with pytest.raises(ValueError, match=error):
        prepare(protein, tmp_path, 42, None)
    assert not list(tmp_path.iterdir())


def test_tampered_snapshot_is_rejected() -> None:
    protein = _protein(_record())
    asset = replace(protein.assets[0], data=b"replaced")
    with pytest.raises(ValueError, match="SHA-256"):
        validate_source(replace(protein, assets=(asset,)))
    with pytest.raises(ValueError, match="from_rcsb"):
        validate_source(replace(protein, assets=(asset, asset)))
