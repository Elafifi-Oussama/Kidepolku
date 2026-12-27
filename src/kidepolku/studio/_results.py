"""One list of everything that was calculated in this folder."""

from __future__ import annotations

import json
import re
from collections.abc import Iterator
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from ._history import history

Data = dict[str, Any]
_FOLDER = re.compile(r"[0-9]{3,6}")
_LIMIT = 1024**2
# The words that say best what a study without molecule blocks is about.
_SUBJECT = ("substance", "molecule", "smiles", "structure", "atoms", "sequence")
_STATE = ("temperature", "ensemble", "time")


def _small(path: Path) -> str:
    if path.is_symlink() or not path.is_file() or path.stat().st_size > _LIMIT:
        raise ValueError("Missing or unsupported file.")
    return path.read_text(encoding="utf-8")


def _parts(lines: list[str]) -> list[tuple[str, str]]:
    """List the molecules of a study with their counts. A file name says more than 'protein'."""
    found: list[tuple[str, str]] = []
    for line in lines:
        if block := re.match(r"molecule ([\w-]+):\s*(\S+)", line):
            found.append((block[1], block[2]))
        elif (file := re.match(r"\s+file:\s*(\S+)", line)) and found:
            found[-1] = (Path(file[1]).name.split(".")[0], found[-1][1])
    return found


def _study(folder: Path) -> Data:
    """Describe one finished study from its own files, without checking it again."""
    record = json.loads(_small(folder / "results.json"))
    lines = _small(folder / "request.study").splitlines()
    words = dict(x.split(": ", 1) for x in lines if re.match(r"[a-z]+: \S", x))
    parts = _parts(lines)
    if lines and lines[0].startswith("# "):
        title = lines[0][2:]
    elif parts:
        title = " + ".join(x if n in ("1", "fill") else f"{n} {x}" for x, n in parts)
    else:
        subject = next((words[k] for k in _SUBJECT if k in words), "")
        state = [words[k] for k in _STATE if k in words] if "substance" in words else []
        title = ", ".join(x for x in (subject, *state) if x)
    when = (folder / "results.json").stat().st_mtime
    return dict(
        id=folder.name,
        kind=words.get("study", "fluid" if "substance" in words else ""),
        title=title.strip()[:160] or folder.name,
        date=datetime.fromtimestamp(when, UTC).isoformat(),
        engines=[str(r["engine"]) for r in record["results"]],
        state="saved",
        names=[name for name, _ in parts] or [title],
    )


def finished(root: Path) -> Iterator[Data | None]:
    """Read the finished studies of one folder, the last one first. None is unreadable."""
    if not root.is_dir():
        return
    for folder in sorted(root.iterdir(), reverse=True):
        if not _FOLDER.fullmatch(folder.name) or folder.is_symlink():
            continue
        if not (folder / "results.json").is_file():
            continue  # It failed, or it is still running.
        try:
            yield _study(folder)
        except (ValueError, KeyError, TypeError, OSError):
            yield None


def listing(root: Path) -> Data:
    """List every finished calculation, the newest first."""
    past = history(root, [])
    skipped: int = past["skipped"]
    rows: list[Data] = [
        dict(
            id=r["id"],
            route="run",
            kind=r["settings"]["kind"],
            title=r["title"],
            date=r["date"],
            engines=[r["settings"]["engine"]],
            state=r["state"],
        )
        for r in past["rows"]
    ]
    for route, folder in (("study", root / "studies"), ("fluid", root / "fluids")):
        for row in finished(folder):
            if row is None:
                skipped += 1
                continue
            del row["names"]
            rows.append(dict(row, route=route))
    rows.sort(key=lambda r: datetime.fromisoformat(r["date"]), reverse=True)
    return dict(rows=rows, skipped=skipped)
