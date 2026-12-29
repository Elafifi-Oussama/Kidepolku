"""One record for every prepared molecule, and the study that uses it.

A record says where a molecule came from, what was removed, added, predicted or chosen,
and which molecule blocks a study needs. It holds no engine and no simulation setting.
"""

from __future__ import annotations

import json
import math
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from hashlib import sha256
from importlib import import_module
from pathlib import Path
from typing import Any

from ._pack import side_for

FORMAT = "kidepolku-preparation-1"
# How the starting coordinates were obtained. A predicted model is never called a structure.
ORIGINS = ("experimental", "predicted", "calculated", "given")
WHAT = ("kept", "removed", "added", "predicted", "chosen", "assigned")
STRUCTURES = (".pdb", ".ent")
COMPOUNDS = (".sdf", ".mol", ".smi")
_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]{0,39}")
_LABEL = re.compile(r"[A-Za-z][A-Za-z0-9_-]{0,19}")
_KEYS = {
    "format", "name", "kind", "title", "source", "atoms", "changes", "options", "choices",
    "problems", "molecules", "extent_nm", "files", "tools",
}  # fmt: skip


class PreparationError(ValueError):
    """Name what is wrong with an input and what the researcher can do."""


@dataclass(frozen=True)
class Prepared:
    """A reviewable preparation. files holds the original, the result and nothing else."""

    record: dict[str, Any]
    files: dict[str, bytes] = field(repr=False)

    @property
    def ok(self) -> bool:
        """Report whether the molecules can go into a study."""
        problems = self.record["problems"]
        return bool(self.record["molecules"]) and all(
            p["severity"] != "error" for p in problems
        )

    def save(self, folder: str | Path) -> list[Path]:
        """Write the files and the record. A file with other content is never replaced."""
        folder = Path(folder)
        folder.mkdir(parents=True, exist_ok=True)
        text = json.dumps(self.record, indent=1, ensure_ascii=False, allow_nan=False) + "\n"
        found = self.files | {f"{self.record['name']}.preparation.json": text.encode()}
        for name, data in found.items():
            path = folder / name
            if path.is_symlink() or (path.exists() and path.read_bytes() != data):
                raise PreparationError(
                    f"{name} already exists with other content. Choose another name."
                )
        for name, data in found.items():
            (folder / name).write_bytes(data)
        return [folder / name for name in found]


def record(
    *,
    name: str,
    kind: str,
    title: str,
    source: Mapping[str, Any],
    atoms: Mapping[str, int],
    changes: Sequence[Mapping[str, Any]],
    options: Sequence[Mapping[str, Any]],
    choices: Mapping[str, Any],
    problems: Sequence[Mapping[str, str]],
    molecules: Sequence[Mapping[str, Any]],
    extent_nm: float,
    files: Mapping[str, bytes],
    tools: Mapping[str, str],
) -> dict[str, Any]:
    """Assemble a record and refuse one that breaks the shared shape."""
    made: dict[str, Any] = dict(
        format=FORMAT,
        name=name,
        kind=kind,
        title=title,
        source=dict(source),
        atoms=dict(atoms),
        changes=[dict(c) for c in changes],
        options=[dict(o) for o in options],
        choices=dict(choices),
        problems=[dict(p) for p in problems],
        molecules=[dict(m) for m in molecules],
        extent_nm=float(extent_nm),
        files={
            n: dict(bytes=len(d), sha256=sha256(d).hexdigest()) for n, d in files.items()
        },
        tools=dict(tools),
    )
    check_record(made)
    return made


def check_record(data: Mapping[str, Any]) -> None:
    """Refuse a record with missing, unknown or contradictory entries."""

    def need(good: bool, text: str) -> None:
        if not good:
            raise PreparationError(f"preparation record: {text}.")

    need(data.get("format") == FORMAT and set(data) == _KEYS, "unknown format or entries")
    need(bool(_NAME.fullmatch(data["name"])), "use letters, digits, _ and - in the name")
    need(data["kind"] in ("protein", "molecule"), "kind is protein or molecule")
    source = data["source"]
    need(
        set(source)
        == {"database", "id", "url", "fetched_at", "sha256", "citation", "origin"},
        "the source lists database, id, url, fetched_at, sha256, citation and origin",
    )
    need(source["origin"] in ORIGINS, f"origin is one of {', '.join(ORIGINS)}")
    for change in data["changes"]:
        need(
            set(change) == {"what", "subject", "reason", "by", "setting"}
            and change["what"] in WHAT
            and change["by"] in ("source", "program", "researcher"),
            "a change lists what, subject, reason, by and setting",
        )
    names = [o["setting"] for o in data["options"]]
    need(len(set(names)) == len(names), "an option appears twice")
    need(set(names) == set(data["choices"]), "options and choices name the same settings")
    for option in data["options"]:
        need(
            set(option) == {"setting", "type", "label", "help", "values", "value"}
            and option["type"] in ("one", "many", "number", "yes")
            and option["value"] == data["choices"][option["setting"]],
            "an option lists setting, type, label, help, values and value",
        )
    for problem in data["problems"]:
        need(
            set(problem) == {"severity", "message", "fix"}
            and problem["severity"] in ("error", "warning"),
            "a problem lists severity, message and fix",
        )
    labels = [m["name"] for m in data["molecules"]]
    need(len(set(labels)) == len(labels), "two molecules have the same name")
    for m in data["molecules"]:
        need(
            set(m) == {"name", "count", "lines", "charge", "atoms", "mass"}
            and bool(_LABEL.fullmatch(m["name"]))
            and type(m["count"]) is int
            and m["count"] > 0
            and type(m["charge"]) is int,
            "a molecule lists name, count, lines, charge, atoms and mass",
        )


def prepare(
    data: bytes,
    filename: str,
    *,
    name: str | None = None,
    source: Mapping[str, Any] | None = None,
    choices: Mapping[str, Any] | None = None,
) -> Prepared:
    """Prepare one local file or database record. No service is contacted.

    Everything that needs a decision comes back as an option with its current value. Call
    again with other choices to change it. An unsuitable input raises PreparationError only
    if there is nothing to show. Otherwise the record names the problems.
    """
    suffix = Path(filename).suffix.casefold()
    stem = re.sub(r"[^A-Za-z0-9_-]+", "-", name or Path(filename).stem).strip("-_")[:40]
    if not _NAME.fullmatch(stem):
        raise PreparationError("Give the molecule a name with letters or digits.")
    given = dict(
        dict(
            database="local file",
            id=Path(filename).name,
            url=None,
            fetched_at=None,
            citation=None,
            origin="given",
        ),
        **(source or {}),
    )
    given["sha256"] = sha256(data).hexdigest()
    if suffix in STRUCTURES:
        module = import_module("kidepolku._prepare_structure")
    elif suffix in COMPOUNDS:
        module = import_module("kidepolku._prepare_compound")
    else:
        raise PreparationError(
            f"{Path(filename).name}: use {', '.join((*STRUCTURES, *COMPOUNDS))}."
        )
    found: Prepared = module.review(data, suffix, stem, given, dict(choices or {}))
    return found


@dataclass(frozen=True)
class Medium:
    """What surrounds the prepared molecules, and how long to simulate. None means no water."""

    water: str | None = "TIP3P"
    neutralize: bool = True
    salt: float = 0.0  # mol/L of added NaCl
    padding: float = 1.0  # nm
    temperature: float = 300.0  # K
    pressure: float = 1.0  # bar
    time: float = 20.0  # ps of the last stage
    engine: str = "all"
    seed: int = 42
    cores: int = 1


def _heading(found: Mapping[str, Any]) -> str:
    """Name a structure by its identifier. The titles of the PDB are long and alike."""
    title = " ".join(found["title"].split())[:120]
    known = found["source"]["id"]
    named = (
        found["kind"] == "protein" and known and known.casefold() not in title.casefold()
    )
    return f"{Path(known).stem}: {title}" if named else title


def compose(found: Mapping[str, Any], medium: Medium) -> str:
    """Write a complete study for one record. Every added ion is visible in the text."""
    check_record(found)
    if not found["molecules"]:
        raise PreparationError("Solve the problems of this preparation first.")
    m = medium
    where = found["source"]
    out = [
        f"# {_heading(found)}",
        f"# From {where['database']} {where['id']}. Every change is listed in "
        f"{found['name']}.preparation.json",
        "study: simulation",
        "",
    ]
    counts: dict[str, int] = {}
    for item in found["molecules"]:
        counts[item["name"]] = item["count"]
        out += [f"molecule {item['name']}: {item['count']}"]
        out += [f"  {line}" for line in item["lines"]] + [""]
    net = sum(item["charge"] * item["count"] for item in found["molecules"])
    ions = {"sodium": 0, "chloride": 0}
    if m.neutralize and net:
        ions["chloride" if net > 0 else "sodium"] += abs(net)
    pairs = 0
    if m.salt:
        side = side_for(found["extent_nm"], m.padding)
        one = 1 / (side**3 * 0.602214076)  # mol/L of a single pair in this box
        pairs = round(m.salt / one)
        if not pairs:
            wider = ((1 / (m.salt * 0.602214076)) ** (1 / 3) - found["extent_nm"]) / 2
            raise PreparationError(
                f"salt: {m.salt:g} mol/L is less than one pair of ions in this box of "
                f"{side:.3g} nm, so the study would hold no salt. Use {one:.2g} mol/L or "
                f"{math.ceil(10 * wider) / 10:g} nm of padding for one pair, or no salt."
            )
        ions = {k: v + pairs for k, v in ions.items()}
    if any(ions.values()) and m.water is None:
        raise PreparationError("Ions have parameters for water only. Choose a water model.")
    own = any("model:" in x for i in found["molecules"] for x in i["lines"])
    if m.water == "SPC" and (own or any(ions.values())):
        raise PreparationError(
            "The ions have parameters for TIP3P and SPC/E water, not for SPC. Choose one of "
            "these waters, or no salt and an uncharged molecule."
        )
    if pairs:
        many = "pair" if pairs == 1 else "pairs"
        out += [
            f"# NaCl: {pairs} {many}, {pairs * one:.3g} mol/L in this box, "
            f"asked for {m.salt:g} mol/L"
        ]
    for ion, count in ions.items():
        if count:
            label = ion if ion not in counts else f"added-{ion}"
            model = {"sodium": "Na+", "chloride": "Cl-"}[ion]
            out += [f"molecule {label}: {count}", f"  model: {model}", ""]
    if m.water is not None:
        out += ["molecule water: fill", f"  model: {m.water}", ""]
    warm = min(10.0, m.time)
    # padding follows one molecule of more than three atoms. Carbon dioxide, dissolved ions
    # and salts of two molecules get the same edge written out.
    alone = sum(i["count"] for i in found["molecules"] if i["atoms"] > 3) == 1
    side = side_for(found["extent_nm"], m.padding)
    out += [
        f"padding: {m.padding:g} nm" if alone else f"box: {side:.4g} nm",
        "cutoff: 0.9 nm",
        f"temperature: {m.temperature:g} K",
        f"seed: {m.seed}",
        *([f"cores: {m.cores}"] if m.cores != 1 else []),
        "",
        f"stage warm: {warm:g} ps",
        "  ensemble: NVT",
        f"stage run: {m.time:g} ps",
    ]
    out += (
        ["  ensemble: NVT"]
        if m.water is None
        else ["  ensemble: NPT", f"  pressure: {m.pressure:g} bar"]
    )
    out += ["", f"engine: {m.engine}"]
    return "\n".join(out) + "\n"
