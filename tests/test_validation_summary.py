"""Synthetic boundary conditions for the anonymous pilot. No participant observations."""

import csv
import subprocess
import sys
from pathlib import Path

import pytest

KIT = Path(__file__).parents[1] / "docs" / "validation"
TEMPLATE = KIT / "SESSION_DATA.csv"


def run_report(path: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(KIT / "summarize.py"), str(path)],
        capture_output=True,
        text=True,
    )


def test_blank_template() -> None:
    result = run_report(TEMPLATE)
    assert result.returncode == 0
    assert "No closed sessions" in result.stdout
    with TEMPLATE.open() as file:
        rows = list(csv.DictReader(file))
    assert len(rows) == 15 and all(
        not v for r in rows for k, v in r.items() if k != "session"
    )


@pytest.mark.parametrize(
    "fresh,found,yes,decision",
    [
        (10, 84, 8, "Numeric gates met"),
        (9, 84, 8, "Hold expansion"),
        (10, 83, 8, "Hold expansion"),
        (10, 84, 7, "Hold expansion"),
        (1, 7, 1, "Decision pending"),
    ],
)
def test_thresholds(
    tmp_path: Path, fresh: int, found: int, yes: int, decision: str
) -> None:
    with TEMPLATE.open() as file:
        rows = list(csv.DictReader(file))
    count = 1 if fresh == 1 else 15
    for i, r in enumerate(rows[:count]):
        r.update(
            state="closed",
            route="fresh" if i < fresh else "prepared",
            engine="present",
            install_failed="0" if i < fresh else "",
            a_start_s="0",
            ready_s="200",
            a_end_s="310",
            a_ok="1",
            a_hints="0",
            b_start_s="310",
            b_end_s="1010",
            b_mode="real",
            b_ok="1",
            b_hints="1",
            c_start_s="1010",
            c_end_s="1500",
            c_hints="1",
            would_try="yes" if i < yes else "unsure",
        )
        for j in range(7):
            r[f"checked_{j + 1:02}"] = str(int(i * 7 + j < found))
            r[f"manual_{j + 1:02}"] = "0"
    path = tmp_path / "data.csv"
    with path.open("w") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    result = run_report(path)
    assert result.returncode == 0 and decision in result.stdout
    assert f"Checked detections {found}/{count * 7}" in result.stdout
    assert "Fresh post-install median seconds 810" in result.stdout
    assert f"Fresh core under 1 h {fresh}/{count}" in result.stdout
    assert f"Recovered {sum(k % 7 < 5 for k in range(found))}" in result.stdout


def test_reject_duplicate_and_unapproved_fields(tmp_path: Path) -> None:
    path = tmp_path / "data.csv"
    path.write_text(TEMPLATE.read_text().replace("P02", "P01"))
    assert run_report(path).returncode == 2
    path.write_text(TEMPLATE.read_text().replace("session,state", "session,free_text"))
    assert run_report(path).returncode == 2
