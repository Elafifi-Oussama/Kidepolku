"""Protect the distinction between local fixtures and independent field observations."""

import csv
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

import kidepolku

DOCS = Path(__file__).parents[1] / "docs"
DECISION = (DOCS / "RELEASE_DECISION.md").read_text(encoding="utf-8")
KIT = DOCS / "validation"


def summarize(path: Path) -> str:
    return subprocess.check_output(
        [sys.executable, str(KIT / "summarize.py"), str(path)], text=True
    ).strip()


def test_hold_uses_frozen_sources() -> None:
    pins = re.findall(r"^\| `([\w./]+)` \| `([a-f0-9]{64})` \|$", DECISION, re.M)
    assert len(set(pins)) == 6
    for name, digest in pins:
        assert hashlib.sha256((DOCS / name).read_bytes()).hexdigest() == digest
    result = summarize(KIT / "SESSION_DATA.csv")
    assert result == "No closed sessions. Decision pending." and result in DECISION
    manifest = Path(kidepolku.__file__).parent / "data" / "candidate.json"
    data = json.loads(manifest.read_bytes())
    assert data["release"] is data["submission"] is False
    assert "**HOLD v1.0.**" in DECISION and "zero independent researcher trials" in DECISION


@pytest.mark.parametrize(
    "duration,mode,route,expected",
    [
        (3599, "real", "fresh", 1),
        (3600, "real", "fresh", 0),
        (3599, "dry", "fresh", 0),
        (3599, "real", "rescue", 0),
    ],
)
def test_pilot_cannot_award_release(
    duration: int, mode: str, route: str, expected: int, tmp_path: Path
) -> None:
    # A single invented boundary case may only test the aggregator.
    with (KIT / "SESSION_DATA.csv").open() as stream:
        row = next(csv.DictReader(stream))
    row.update(
        state="closed",
        route=route,
        engine="present",
        install_failed=str(int(route == "rescue")),
        a_start_s="0",
        ready_s="10",
        a_end_s="20",
        a_hints="0",
        a_ok="1",
        b_start_s="20",
        b_end_s=str(duration),
        b_hints="0",
        b_mode=mode,
        b_ok="1",
    )
    path = tmp_path / "synthetic.csv"
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(row))
        writer.writeheader()
        writer.writerow(row)
    report = summarize(path)
    assert f"Fresh core under 1 h {expected}/1" in report
    assert report.endswith("Decision pending. Complete 15 sessions.")
