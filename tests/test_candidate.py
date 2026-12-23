"""Published evidence must point to local test bytes and never advertise cluster use."""

import hashlib
import json
import re
from pathlib import Path
from unittest.mock import patch

import pytest

import kidepolku
from kidepolku import capability


def test_inventory() -> None:
    root = Path(__file__).parents[1]
    raw = (Path(kidepolku.__file__).parent / "data" / "candidate.json").read_bytes()
    data = json.loads(raw)
    assert data["release"] is data["submission"] is False
    expected = {f"M{n:02}" for n in range(1, 81)}
    assert set(data["disposition"]) == expected
    assert {m for row in data["profiles"].values() for m in row["methods"]} == {
        m for m, status in data["disposition"].items() if status != "later"
    }
    matrix = (root / "docs" / "METHOD_COVERAGE_MATRIX.md").read_text()
    assert sorted(re.findall(r"^\| (M\d\d) ·", matrix, re.M)) == sorted(expected)
    roadmap = (root / "docs" / "METHOD_ROADMAP.md").read_text()
    assert data["disposition"] == {
        s.split()[1]: s.split("|")[-2].strip()
        for s in roadmap.splitlines()
        if re.match(r"^\| M\d\d ·", s)
    }
    for name in data["profiles"]:
        profile = capability(name)
        assert profile.manifest_sha256 == hashlib.sha256(raw).hexdigest()
        assert profile.limit and profile.evidence and profile.providers
        assert set(profile.methods) <= expected
        assert not any(data["disposition"][m] == "later" for m in profile.methods)
        for file, digest in profile.evidence.items():
            assert hashlib.sha256((root / file).read_bytes()).hexdigest() == digest


def test_no_launch() -> None:
    with (
        patch("subprocess.run", side_effect=AssertionError),
        patch("socket.socket.connect", side_effect=AssertionError),
    ):
        assert capability("mpi").status == "experimental"
        assert capability("batch").status == "dry-run"
        assert capability("preflight").status == "local-test"
        with pytest.raises(ValueError, match="Unregistered"):
            capability("live-csc")
