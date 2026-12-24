"""Check reviewed repository skills offline with no installer or skill execution."""

import hashlib
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
POLICY = b"policy:\n  allow_implicit_invocation: false\n"
FILES = {"SKILL.md", "agents/openai.yaml"}
NAMES = {
    "check-skills",
    "kp-lammps-review",
    "kp-md-review",
    "kp-evidence-check",
    *(
        f"kidepolku-{name}"
        for name in (
            "scientific-validation",
            "engine-development",
            "numerical-accuracy",
            "hpc-benchmarking",
            "reproducibility",
            "trajectory-analysis",
            "quantum-chemistry",
            "performance-optimization",
            "studio-development",
            "release-audit",
        )
    ),
}


def _require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


def _members(directory: Path, expected: set[str]) -> None:
    _require(not directory.is_symlink() and directory.is_dir(), f"bad folder {directory}")
    entries = {item.name for item in directory.iterdir()}
    _require(entries == expected, f"unexpected inventory in {directory}")


def _read(path: Path) -> bytes:
    _require(not path.is_symlink() and path.is_file(), f"bad file {path}")
    return path.read_bytes()


def _instructions(name: str, raw: bytes) -> None:
    body = raw.decode("utf-8")
    header = re.match(r"---\nname: ([a-z0-9-]+)\ndescription: ([^\n]+)\n---\n", body)
    if not header or header[1] != name or not 1 <= len(header[2].strip()) <= 1024:
        raise ValueError(f"{name} has invalid metadata")
    if name == "check-skills":
        return
    for heading in ("Procedure", "Validation", "Acceptance", "References"):
        _require(f"\n## {heading}\n" in body, f"{name} lacks {heading}")
    paths = re.findall(r"\]\(\.\./\.\./\.\./([^)]+)\)", body)
    _require(bool(paths), f"{name} lacks local references")
    for path in paths:
        ref = (ROOT / path).resolve()
        _require(ref.is_relative_to(ROOT) and ref.is_file(), f"{name} bad reference {path}")
    for test in re.findall(r"\btests/test_[\w]+\.py", body):
        _require((ROOT / test).is_file(), f"{name} missing {test}")


def verify(base: Path, lock: Path) -> int:
    """Check a local skill tree against its reviewed lock and project references."""
    _require(not base.parent.is_symlink(), "linked skill parent")
    _members(base, NAMES)
    data = json.loads(_read(lock))
    _require(data["schema"] == 1 and set(data["skills"]) == NAMES, "unexpected lock")
    count = 0
    for name in sorted(NAMES):
        item = data["skills"][name]
        folder = base / name
        external = not name.startswith("kidepolku-")
        files = FILES | ({"LICENSE"} if external else set())
        _members(folder, {"agents", "SKILL.md"} | ({"LICENSE"} if external else set()))
        _members(folder / "agents", {"openai.yaml"})
        _require(set(item["files"]) == files, f"wrong file list for {name}")
        for path in sorted(files):
            raw = _read(folder / path)
            digest = hashlib.sha256(raw).hexdigest()
            _require(digest == item["files"][path], f"{name}/{path} changed")
            count += 1
            if path == "agents/openai.yaml":
                _require(raw == POLICY, f"policy changed for {name}")
            if path == "SKILL.md":
                _instructions(name, raw)
        if external:
            source = item["upstream"]
            _require(
                bool(
                    re.fullmatch(
                        r"https://github\.com/[\w.-]+/[\w.-]+/blob/"
                        r"[0-9a-f]{40}/[\w./-]+/SKILL\.md",
                        source,
                    )
                ),
                f"unpinned {name}",
            )
            original = item["upstream_sha256"]
            _require(bool(re.fullmatch("[0-9a-f]{64}", original)), f"bad digest {name}")
            same = original == item["files"]["SKILL.md"]
            _require(same == (name == "check-skills"), f"unexpected source match {name}")
            _require(item["kind"] == ("verbatim" if same else "adapted"), name)
            _require(item["licence"] == ("Apache-2.0" if same else "MIT"), name)
            if not same:
                _require(source.encode() in _read(folder / "SKILL.md"), f"credit {name}")
        else:
            _require(item["kind"] == "project" and item["licence"] == "Apache-2.0", name)
    return count


if __name__ == "__main__":
    try:
        total = verify(
            ROOT / ".agents/skills", Path(__file__).with_name("skills.lock.json")
        )
    except (OSError, ValueError, KeyError, TypeError) as error:
        sys.exit(f"Skill verification failed — {error}")
    print(f"Verified {len(NAMES)} explicit-only skills and {total} files")
