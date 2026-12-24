"""Check the shipped Classroom calculations and instructor/student interchange."""

import json
import math
import shutil
import subprocess
from pathlib import Path
from typing import Any

import pytest

import kidepolku.studio as studio

_DIR = Path(studio.__file__).parent


def _run(script: str) -> Any:
    node = shutil.which("node")
    if not node:
        pytest.skip("Optional Node.js for the browser calculation tests")
    out = subprocess.run(
        [
            node,
            "-e",
            "globalThis.crypto = require('crypto').webcrypto;\n"
            "globalThis.Learning = require(process.argv[1]);\n"
            "const lab = require(process.argv[2]);\n"
            "const assert = require('node:assert/strict');\n" + script,
            str(_DIR / "learn.js"),
            str(_DIR / "classroom.js"),
        ],
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout)


def test_classroom_is_local_and_packaged() -> None:
    for name in ("classroom.js", "classroom-ui.js"):
        assert f'src="{name}"' in (_DIR / "index.html").read_text()
        source = (_DIR / name).read_text()
        for feature in (
            "api(",
            "fetch(",
            "sendBeacon",
            "localStorage",
            "sessionStorage",
            "document.cookie",
            ".innerHTML",
            "XMLHttpRequest",
            "WebSocket",
        ):
            assert feature not in source


def test_all_classroom_variants_against_independent_formulas() -> None:
    alpha, cases = _run("""
        const cases = [];
        for (const [topic, t] of Object.entries(lab.topics)) {
          for (const setting of t.settings) {
            const a = lab.create(topic, setting, 30, t.prompt);
            const seen = new Set();
            for (let n = 1; n <= 30; n++) {
              const q = lab.exercise(a, n);
              seen.add(JSON.stringify([q.context, q.data]));
              const numbers = q.numeric.map(row => row[2]);
              const r = lab.response(a,n,numbers,q.key,"Reason",Array(4).fill("Undeclared"));
              assert.equal(lab.check(a, JSON.parse(JSON.stringify(r))).correct, 3);
              cases.push([topic,setting,n,numbers,q.options[q.key],q.plot.pair]);
            }
            assert.equal(seen.size, 30);
          }
        }
        console.log(JSON.stringify([lab.alpha,cases]));
    """)
    assert len(alpha) == 76
    assert alpha[0] == ["MET", 26.266, 25.413, 2.842]
    assert alpha[15] == ["GLU", 31.22, 27.341, 4.275]
    assert len(cases) == 330
    assert cases[0][5] == [0, 15]
    for topic, setting, n, numbers, choice, pair in cases:
        if topic == "protein":
            i, j = pair
            assert 0 <= i < j <= 71 and j - i >= 5
            separation = math.dist(alpha[i][1:], alpha[j][1:]) / 10
            limit = float(setting.split()[0])
            assert abs(separation - limit) > 0.015
            expected = (separation, j - i)
            assert choice.startswith("A contact" if separation < limit else "No contact")
        elif topic == "spectrum":
            count, rank = divmod(n - 1, 3)
            shift = (-433.039, -151.506, -245.637)[rank]
            expected = (shift if setting.startswith("STO") else -shift, 18 * (count + 1))
            assert "depend on the calculation setup" in choice
        elif topic == "motion":
            delta = (12 + n - 1) / 100
            duration = (200 + 20 * (n - 1)) * float(setting.split()[0]) / 1000
            expected = (4 * delta if n % 2 else -4 * delta, duration)
            assert choice.startswith("Request more information")
        else:
            assert topic == "liquid"
            x = 1 + (n - 1) / 40
            cutoff = float(setting.split()[0])
            y, c = (1 / x) ** 6, (1 / cutoff) ** 6
            expected = (0.3405 * x, 3.984 * (y * (y - 1) - c * (c - 1)))
            assert choice == ("Repulsive" if 2 * y > 1 else "Attractive")
        assert numbers == pytest.approx(expected, abs=1e-11)


_SETUP = """
    const a = lab.create("protein", "0.8 nm", 12, "Explain your reasoning");
    const r = lab.response(a,1,[0.551,15],2,"One structure only.",Array(4).fill("Undeclared"));
"""


def test_checks_recompute_after_round_trip_without_grading_disclosures() -> None:
    reports = _run(
        _SETUP
        + """
        assert.deepEqual(Object.keys(a).sort(), ["format","id","prompt","setting","size","topic"]);
        assert.notEqual(a.id, lab.create(a.topic,a.setting,a.size,a.prompt).id);
        assert(!("correct" in r || "checks" in r || "key" in r));
        const original = JSON.parse(JSON.stringify(a));
        const variants = [r, {...r,roles:Array(4).fill("AI · Checking")},
            {...r,numbers:[0.550,15.0001],choice:0}, {...r,reason:"Different explanation"}];
        console.log(JSON.stringify(variants.map(v=>lab.check(original,JSON.parse(JSON.stringify(v))))));
    """
    )
    assert [r["correct"] for r in reports] == [3, 3, 0, 3]
    assert reports[0]["ai"]["undeclared"] == 4
    assert reports[1]["ai"]["reported_assisted"] == 4


def test_reject_invalid_files_and_assignment_mismatches() -> None:
    assert _run(
        _SETUP
        + """
        for (const patch of [{size:0},{size:31},{size:1.5},{topic:"__proto__"},
            {setting:"1 fs"},{prompt:" "},{prompt:"x".repeat(501)},{id:23},{format:"old"},
            {answer:"hidden"}])
          assert.throws(()=>lab.validate({...a,...patch}));
        for (const patch of [{id:"1".repeat(24)},{size:2},{setting:"0.6 nm"},
            {topic:"motion",setting:"1 fs"},{prompt:"Unrelated"}])
          assert.throws(()=>lab.check(a,{...r,assignment:{...a,...patch}}), /does not match/);
        for (const patch of [{variant:13},{variant:"1"},{variant:0},{numbers:[null,15]},
            {numbers:[NaN, 15]},{numbers:[Infinity, 15]},{numbers:[1]},{choice:3},{choice:null},
            {correct:3},{reason:" "},{reason:"x".repeat(1201)},{roles:[]},
            {roles:Array(4).fill("Fake")},{format:"other"}])
          assert.throws(()=>lab.check(a,{...r,...patch}));
        console.log(true);
    """
    )


def test_duplicate_variants_cannot_overwrite_or_partially_import() -> None:
    assert _run(
        _SETUP
        + """
        const existing = lab.collect(a, new Map(), [r]);
        const second = {...r,variant:2};
        assert.throws(()=>lab.collect(a, existing, [second, r]), /already present/);
        assert.throws(()=>lab.collect(a, existing, [second, second]), /already present/);
        assert.throws(()=>lab.collect(a, existing, [second, {...r, variant:13}]));
        assert.deepEqual([...existing.keys()], [1]);
        assert.equal(lab.collect(a, existing, [second]).size, 2);
        console.log(true);
    """
    )


def test_private_draft_keeps_partial_answers_but_cannot_be_submitted() -> None:
    assert _run(
        _SETUP
        + """
        const w = {a,slot:2,numbers:["-1.2e-2",""],choice:"0",reason:"نص مؤقت",roles:["AI · Checking"]};
        const file = JSON.parse(JSON.stringify(lab.draftFile(w)));
        assert.deepEqual(lab.readDraft(file),{...w,roles:[w.roles[0],...Array(3).fill("Undeclared")]});
        assert.throws(()=>lab.check(a,file));
        for (const patch of [{choice:0},{numbers:["nan",""]},{numbers:["2e900",""]},
            {roles:[null,null,null,null]},{reason:"x".repeat(1201)},{variant:31},{correct:3}])
          assert.throws(()=>lab.readDraft({...file,...patch}));
        console.log(true);
    """
    )


def test_private_review_rechecks_edited_answers_and_preserves_notes() -> None:
    assert _run(
        _SETUP
        + """
        const second={...r,variant:2};
        const notes=new Map([[2,"Discuss this assumption."]]);
        const original=lab.collect(a,new Map(),[r,second]);
        const file=JSON.parse(JSON.stringify(lab.reviewFile(a,original,notes,2)));
        const read=lab.readReview(file);
        assert.equal(read.selected,2);
        assert.equal(read.notes.get(2),notes.get(2));
        assert.deepEqual([...read.responses.values()],[r,second]);
        assert(!JSON.stringify(file).includes('"correct"'));
        assert.throws(()=>lab.check(a,file));
        assert.throws(()=>lab.readReview({...file,selected:3}));
        assert.throws(()=>lab.readReview({...file,entries:[file.entries[0],file.entries[0]]}));
        file.entries[0].response.numbers[0]=77;
        assert.equal(lab.check(a,lab.readReview(file).responses.get(1)).correct,2);
        file.entries[0].response.assignment.prompt="Other class";
        assert.throws(()=>lab.readReview(file));
        assert.equal(lab.check(a,original.get(1)).correct,3);
        console.log(true);
    """
    )
