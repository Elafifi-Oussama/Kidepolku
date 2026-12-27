"""The evidence of a database record reaches its preparation unchanged."""

from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pytest

from kidepolku._records import (
    from_alphafold,
    from_file,
    from_rcsb,
    from_smiles,
    surroundings,
    usable_cores,
)
from kidepolku.bio._cache import Asset

ASSET = Asset(
    Path("record.pdb"),
    "source",
    "https://files.rcsb.org/download/1UBQ.pdb",
    "2026-12-27T00:00:00+00:00",
    "6",
    "wwPDB entry 1UBQ",
    "0" * 64,
    b"HEADER\nEND\n",
)


def test_experimental_and_predicted_structures_are_told_apart(tmp_path: Path) -> None:
    protein = SimpleNamespace(assets=(ASSET,))
    with patch("kidepolku._records.Protein") as provider:
        provider.from_rcsb.return_value = provider.from_alphafold.return_value = protein
        real = from_rcsb("1ubq", tmp_path, True)
        model = from_alphafold("p0cg48", tmp_path, True)
    assert (real.filename, real.name) == ("1UBQ.pdb", "1UBQ")
    assert real.source == dict(
        database="RCSB PDB",
        id="1UBQ",
        url=ASSET.url,
        fetched_at=ASSET.fetched_at,
        citation=ASSET.citation,
        origin="experimental",
    )
    assert model.source["origin"] == "predicted" and model.name == "AF-P0CG48"
    assert real.data == ASSET.data


def test_typed_and_local_input() -> None:
    typed = from_smiles(" CCO ", "Ethanol,  pure")
    assert typed.data == b"CCO Ethanol, pure\n" and typed.name == "ethanol"
    assert from_file("my file (2).SDF", b"x").name == "my-file-2"
    for wrong in ("", "C C", "C\nC"):
        with pytest.raises(ValueError):
            from_smiles(wrong, "x")
    with pytest.raises(ValueError, match="notes.docx"):
        from_file("notes.docx", b"x")


def test_cores_are_shared_with_the_researcher(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delattr("os.sched_getaffinity", raising=False)
    for threads, used in ((1, 1), (4, 2), (12, 6), (128, 8)):
        monkeypatch.setattr("os.cpu_count", lambda n=threads: n)
        assert usable_cores() == used == surroundings({}).cores
    assert surroundings({"cores": 3}).cores == 3
    with pytest.raises(ValueError, match="cores"):
        surroundings({"cores": 0})
