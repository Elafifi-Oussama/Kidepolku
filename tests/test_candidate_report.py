"""Cross-check the V32 report against the packaged manifest and both guides."""

import json
import re
from pathlib import Path

import kidepolku
from kidepolku import capability

ROOT = Path(__file__).parents[1]
DOCS = ROOT / "docs"
REPORT = (DOCS / "CANDIDATE_VERIFICATION.md").read_text(encoding="utf-8")
MANIFEST = Path(kidepolku.__file__).parent / "data" / "candidate.json"


def test_report_claims() -> None:
    data = json.loads(MANIFEST.read_bytes())
    rows = re.findall(r"^\| ([\w-]+) \| ([\w-]+) \| (\d+) \| .+", REPORT, re.M)
    assert len(rows) == len(data["profiles"])
    assert {name for name, _, _ in rows} == set(data["profiles"])
    for name, status, count in rows:
        profile = capability(name)
        assert status == profile.status
        assert int(count) >= len(profile.evidence)
        assert profile.manifest_sha256 in REPORT
    assert data["release"] is data["submission"] is False


def test_installed_jobs_cover_every_evidence_file() -> None:
    rows = re.findall(r"^\| [a-z]+ \| [^|]+ \| (\d+) \| (`[^|]+) \|$", REPORT, re.M)
    assert len(rows) == 10
    assert sum(int(count) for count, _ in rows) - 12 == 741
    paths = {
        f"tests/test_{stem}.py"
        for _, names in rows
        for stem in re.findall(r"`(\w+)`", names)
    }
    assert all((ROOT / path).is_file() for path in paths)
    evidence = {
        f
        for name in json.loads(MANIFEST.read_bytes())["profiles"]
        for f in capability(name).evidence
    }
    assert evidence <= paths and len(evidence) == 46


def prompts(suffix: str) -> dict[str, str]:
    text = (DOCS / f"LANGUAGE_GUIDE{suffix}.md").read_text(encoding="utf-8")
    examples = re.findall(
        r"^## (V[0-9]+[ab]?) · .*?\n```pycon\n(.*?)\n```", text, re.S | re.M
    )
    result = {}
    for name, block in examples:
        lines = [
            line[4:] for line in block.splitlines() if line.startswith((">>> ", "... "))
        ]
        assert name not in result and lines
        result[name] = "\n".join(lines)
        compile(result[name], name, "exec")
    return result


def test_prompt_parity() -> None:
    english = prompts("")
    assert english == prompts("_AR")
    assert len(english) >= 29
    assert {"V09b", "V29b", "V32", "V33"} <= english.keys()
