"""Run the same local scorer and declaration logic that ships in Studio."""

import hashlib
import json
import shutil
import subprocess
from pathlib import Path
from typing import Any

import pytest

import kidepolku.studio as studio

_SCRIPT = Path(studio.__file__).with_name("learn.js")


def _run(script: str) -> Any:
    node = shutil.which("node")
    if not node:
        pytest.skip("Optional Node.js for the browser calculation tests")
    out = subprocess.run(
        [
            node,
            "-e",
            "globalThis.crypto = require('crypto').webcrypto;\n"
            "const lab = require(process.argv[1]);\n" + script,
            str(_SCRIPT),
        ],
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout)


def test_practice_is_packaged_and_does_not_send_responses() -> None:
    assert 'src="learn.js"' in _SCRIPT.with_name("index.html").read_text()
    source = _SCRIPT.read_text()
    for feature in (
        "api(",
        "fetch(",
        "sendBeacon",
        "localStorage",
        "sessionStorage",
        "document.cookie",
    ):
        assert feature not in source


def test_practice_feedback_and_both_hydrogen_orders() -> None:
    good, reverse, errors = _run("""
        const questions = lab.exercises(20);
        console.log(JSON.stringify([
          lab.practiceReport(questions, ["H2 → O1 → H3", 0.0968, 1, 20000, 2], []),
          lab.practiceReport(lab.exercises(10), ["H3 → O1 → H2", 0.0968, 1, 10000, 2], []),
          lab.practiceReport(questions, ["O1 → H2 → H3", 9.68, 2, 10000, 1], [])
        ]));
    """)
    assert good["correct"] == reverse["correct"] == good["total"] == 5
    assert errors["correct"] == 0
    assert all(item["explanation"] and item["source"] for item in errors["items"])
    assert "44.287" in good["items"][2]["answer"]
    assert good["ai_disclosure"]["undeclared"] == 5


def test_assistance_is_independent_of_scoring_and_blanks_are_unknown() -> None:
    empty, partial, some, none, all_help = _run("""
        const q = lab.exercises(20);
        const yes = "AI · Checking", no = "No AI help";
        const answers = ["H2 → O1 → H3", 0.968, 1, 20000, 2];
        console.log(JSON.stringify([[], [yes, no], [yes, no, yes, no, no],
          Array(5).fill(no), Array(5).fill(yes)].map(d => lab.practiceReport(q, answers, d))));
    """)
    key = "percent_of_applicable_tasks_reporting_help"
    reports = [empty, partial, some, none, all_help]
    assert [r["ai_disclosure"][key] for r in reports] == [None, None, 40, 0, 100]
    assert partial["ai_disclosure"]["undeclared"] == 3
    assert some["ai_disclosure"]["reported_assisted"] == 2
    assert all(r["correct"] == 4 and r["items"] == empty["items"] for r in reports)


def test_no_false_zero_and_invalid_reports_refused() -> None:
    data = _run("""
        const assert = require('node:assert/strict');
        assert.throws(() => lab.disclosure(["One"], ["Invented role"], true));
        assert.throws(() => lab.disclosure(["One"], ["Not applicable"], false));
        assert.throws(() => lab.practiceReport(lab.exercises(20), [], []));
        console.log(JSON.stringify(lab.disclosure(["One"], ["Not applicable"], true)));
    """)
    assert data["applicable"] == 0
    assert data["percent_of_applicable_tasks_reporting_help"] is None


def test_separate_statement_hashes_export_without_copying_the_work() -> None:
    data = _run("""
        const job = {id:"run123", results:{value:83, title:"H₂O · α"}};
        const answers = ["AI · Other help", "No AI help", "Not applicable",
                         "Not applicable", "No AI help"];
        const before = JSON.stringify(job, null, 2);
        (async () => {
          const report = await lab.resultReport(job, answers, false);
          const after = JSON.stringify(job, null, 2);
          job.results.value += 1;
          const other = await lab.resultReport(job, answers, true);
          console.log(JSON.stringify({before,after,report,other}));
        })();
    """)
    report = data["report"]
    assert data["before"] == data["after"]
    assert report["result_sha256"] == hashlib.sha256(data["before"].encode()).hexdigest()
    assert report["result_sha256"] != data["other"]["result_sha256"]
    assert report["result_type"] != data["other"]["result_type"]
    assert "results" not in report and "provenance" not in report
    assert report["ai_disclosure"]["applicable"] == 3
    assert report["ai_disclosure"]["percent_of_applicable_tasks_reporting_help"] == 33.3
