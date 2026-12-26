"""Run any GROMACS analysis on the result of any engine, and any engine program as it is.

GROMACS reads its own formats. Every run of the study language keeps whole molecules in
trajectory.xyz, so the last stage of a LAMMPS or OpenMM run becomes a GROMACS trajectory
with the same topology. The tools are those of GROMACS. Kidepolku does not check them.
"""

from __future__ import annotations

import hashlib
import json
import re
import shutil
import struct
import subprocess
import sys
import time
from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field, replace
from datetime import UTC, datetime
from difflib import get_close_matches
from functools import cache
from importlib.metadata import version
from pathlib import Path
from threading import Event
from typing import Any

from ._blocks import Block, StudyError
from ._engine import native_text
from ._fluid import _run, find
from ._setup import Setup
from ._translate import _gromacs_structure as structure
from ._translate import label, limits, translate

INPUTS = "tools/input"
# These start or prepare a simulation. The words of the study do that.
_REFUSED = ("mdrun", "grompp", "tune_pme", "nonbonded-benchmark", "help")
_NUMBERED = re.compile(r"\d{3}-[a-z0-9_-]+")


@dataclass(frozen=True)
class Request:
    """One GROMACS tool with its own options and the groups it asks for."""

    name: str
    options: tuple[str, ...] = ()
    groups: tuple[str, ...] = ()

    def text(self) -> str:
        """Write the request as it appears in a study."""
        body = f"tool {self.name}: {' '.join(_quoted(x) for x in self.options)}".rstrip()
        return body + (f"\n  groups: {' '.join(self.groups)}" if self.groups else "")


@dataclass(frozen=True)
class Option:
    """One option of a GROMACS tool, read from the help of that tool."""

    flag: str
    kind: str  # input, output or value
    types: tuple[str, ...]
    default: str
    optional: bool
    about: str


@dataclass(frozen=True)
class Plot:
    """A graph written by GROMACS, with its own titles and units."""

    file: str
    title: str
    x: str
    y: str
    names: tuple[str, ...]
    columns: tuple[tuple[float, ...], ...] = field(repr=False)


@dataclass(frozen=True)
class ToolRun:
    """The files and graphs of one tool."""

    name: str
    directory: Path
    command: tuple[str, ...]
    plots: tuple[Plot, ...]
    files: tuple[str, ...]
    lines: tuple[str, ...]  # numbers that the tool itself reports


def _quoted(text: str) -> str:
    return f'"{text}"' if re.search(r"\s", text) or not text else text


def split(text: str) -> tuple[str, ...]:
    """Split options at spaces and keep quoted selections together."""
    found = re.findall(r'"([^"]*)"|\'([^\']*)\'|(\S+)', text)
    return tuple(a or b or c for a, b, c in found)


def read(block: Block) -> Request:
    """Read a line such as 'tool msd: -sel water_O'."""
    name = block.label.removeprefix("GROMACS ").strip()
    groups: tuple[str, ...] = ()
    options = list(split(block.value))
    for part in block.children():
        if part.word == "groups":
            groups = split(part.value)
        elif part.word == "options":
            options += split(part.value)
        else:
            raise StudyError(f"Line {part.line}: a tool takes options and groups.")
    try:
        return checked(Request(name, tuple(options), groups))
    except ValueError as exc:
        raise StudyError(f"Line {block.line}: tool {name}: {exc}") from None


def checked(request: Request, *, inside: bool = True) -> Request:
    """Refuse unknown tools and, for shared studies, names that leave the folder."""
    from ._catalogue import tools

    names = [t.name for t in tools("GROMACS") if t.kind == "command"]
    if request.name not in names:
        near = get_close_matches(request.name, names, 1)
        hint = f" Did you mean {near[0]}?" if near else " List them with: kidepolku tools"
        raise ValueError(f"GROMACS has no such tool.{hint}")
    if request.name in _REFUSED:
        raise ValueError("this prepares or runs a simulation. Use the words of the study.")
    if any("\n" in x or "\r" in x or "\0" in x for x in request.options + request.groups):
        raise ValueError("write each option on one line.")
    if inside:
        for word in request.options:
            # A selection may divide, for example 'x / 2'. A file name may not hold these.
            if re.search(r"[\\/]", word) and " " not in word:
                raise ValueError(f"{word[:60]!r}: write a file name without a folder.")
            if ".." in word:
                raise ValueError(f"{word[:60]!r}: write a file name without a folder.")
    return request


@cache
def options(name: str) -> tuple[Option, ...]:
    """Ask GROMACS which options a tool has."""
    (gmx,) = find("GROMACS")
    done = subprocess.run(
        [gmx, "-quiet", "help", name],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=60,
    )
    rows: list[Option] = []
    kind = "value"
    for line in done.stdout.splitlines():
        if line.startswith("Options to specify"):
            kind = "output" if "output" in line else "input"
            kind = "both" if "input/output" in line else kind
        elif line.startswith("Other options"):
            kind = "value"
        elif match := re.match(
            r" (-\S+)\s+(?:(\[?<[^>]*>(?: \[\.\.\.\])?\]?)\s*)?(?:\(([^)]*)\))?\s*(\(Opt\.\))?",
            line,
        ):
            types = tuple(re.findall(r"\.\w+", match[2] or ""))
            rows.append(Option(match[1], kind, types, match[3] or "", bool(match[4]), ""))
        elif rows and line.startswith(" " * 11):
            about = f"{rows[-1].about} {line.strip()}".strip()
            rows[-1] = replace(rows[-1], about=about)
    return tuple(rows)


def describe(name: str) -> str:
    """Return the description that GROMACS gives for one tool."""
    (gmx,) = find("GROMACS")
    done = subprocess.run(
        [gmx, "-quiet", "help", name],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=60,
    )
    found = re.search(r"(?s)DESCRIPTION\n\n(.*?)\n\nOPTIONS", done.stdout)
    return found[1] if found else ""


# Preparing the files that the tools read


def groups_of(setup: Setup) -> dict[str, list[int]]:
    """Name every group: all atoms, each molecule and each atom of a molecule."""
    found: dict[str, list[int]] = {"System": list(range(setup.atoms))}
    for kind, first in setup.molecules:
        for i, site in enumerate(kind.sites):
            found.setdefault(kind.name, []).append(first + i)
            found.setdefault(f"{kind.name}_{site.name}", []).append(first + i)
    return found


def _index(setup: Setup) -> str:
    rows = []
    for name, atoms in groups_of(setup).items():
        rows.append(f"[ {name} ]")
        rows += [
            " ".join(str(a + 1) for a in atoms[i : i + 15])
            for i in range(0, len(atoms), 15)
        ]
    return "\n".join(rows) + "\n"


def _frames(path: Path, stage: str) -> Iterator[tuple[int, float, list[float], Any]]:
    """Read one stage of trajectory.xyz in nm."""
    import numpy as np

    with path.open(encoding="ascii") as lines:
        for head in lines:
            info = next(lines)
            count = int(head)
            rows = [next(lines) for _ in range(count)]
            if f" stage={stage} " not in info:
                continue
            cell = re.search(r'Lattice="([^"]+)"', info)
            step = re.search(r"step=(\d+)", info)
            time_ps = re.search(r"time_ps=(\S+)", info)
            if not cell or not step or not time_ps:
                raise ValueError(f"{path.name} was not written by this version.")
            box = [float(v) / 10 for v in cell[1].split()]
            x = np.array([r.split()[1:4] for r in rows], dtype=float) / 10
            yield int(step[1]), float(time_ps[1]), box, x


def _write_trr(path: Path, frames: Iterator[tuple[int, float, list[float], Any]]) -> int:
    """Write positions in the GROMACS TRR format, in single precision."""
    number = 0
    with path.open("xb") as out:
        for step, now, box, x in frames:
            number += 1
            n = len(x)
            out.write(struct.pack(">3i", 1993, 13, 12) + b"GMX_trn_file")
            sizes = (0, 0, 36, 0, 0, 0, 0, 12 * n, 0, 0, n, step, 0)
            out.write(struct.pack(">13i2f", *sizes, now, 0.0))
            out.write(struct.pack(">9f", *box))
            out.write(x.astype(">f4").tobytes())
    return number


def prepare(setup: Setup, engine: str, folder: Path, stop: Event | None) -> Path:
    """Write trajectory, run input and index for the tools, once for each run."""
    home = folder / INPUTS
    # Inputs from another version may lack what this one writes, so they are made again.
    made_by = version("kidepolku")
    try:
        if json.loads(native_text(home / "ready.json")).get("kidepolku") == made_by:
            return home
    except (OSError, ValueError):
        pass
    if home.exists():
        shutil.rmtree(home)
    home.mkdir(parents=True)
    # Native lines belong to one engine. The tools need the molecules only.
    plain = replace(setup, native=())
    last = len(setup.stages)
    name = label(last, setup.stages[-1])
    notes: dict[str, Any] = dict(
        stage=setup.stages[-1].name, engine=engine, kidepolku=made_by
    )
    if engine == "GROMACS":
        for ending in ("trr", "edr"):
            shutil.copyfile(folder / f"{name}.{ending}", home / f"run.{ending}")
    else:
        source = folder / "trajectory.xyz"
        if not source.is_file():
            raise ValueError(f"{engine}: this run has no trajectory.xyz.")
        count = _write_trr(home / "run.trr", _frames(source, setup.stages[-1].name))
        if not count:
            raise ValueError(f"{engine}: the last stage has no saved structures.")
        notes["frames"] = count
    if problems := limits(plain, "GROMACS"):
        notes["no_tpr"] = " ".join(problems)
        text = structure(plain)
        (home / "run.gro").write_text(text, encoding="ascii", newline="\n")
    else:
        # The same run input for every engine, so a tool sees the same molecules each time.
        files = translate(plain, "GROMACS").files
        for item in ("system.top", "system.gro", f"{name}.mdp"):
            (home / item).write_text(files[item], encoding="utf-8", newline="\n")
        (gmx,) = find("GROMACS")
        args = [gmx, "grompp", "-f", f"{name}.mdp", "-p", "system.top"]
        args += ["-c", "system.gro", "-o", "run.tpr", "-po", "out.mdp"]
        _run("GROMACS", [*args, "-maxwarn", "20"], home, "grompp.txt", stop)
    (home / "index.ndx").write_text(_index(setup), encoding="ascii", newline="\n")
    (home / "ready.json").write_text(json.dumps(notes, indent=1) + "\n", encoding="utf-8")
    return home


# Running one tool


def _attach(request: Request, home: Path, folder: Path, engine: str) -> list[str]:
    """Add the files of the run for every input that the request does not name."""
    given = set(request.options)
    args: list[str] = []
    ready = {
        "-f": ((".trr", ".xtc"), home / "run.trr"),
        "-s": ((".tpr",), home / "run.tpr"),
        "-n": ((".ndx",), home / "index.ndx"),
    }
    for item in options(request.name):
        if item.kind == "output" or item.kind == "value" or item.flag in given:
            continue
        types, path = ready.get(item.flag, ((), home))
        if set(types) & set(item.types):
            if path.is_file():
                args += [item.flag, str(path)]
            elif ".gro" in item.types and (home / "run.gro").is_file():
                args += [item.flag, str(home / "run.gro")]
            elif not item.optional:
                why = json.loads(native_text(home / "ready.json")).get("no_tpr", "")
                raise ValueError(f"{request.name} needs a GROMACS run input. {why}")
        elif ".edr" in item.types and (item.flag == "-f" or not item.optional):
            if not (home / "run.edr").is_file():
                raise ValueError(
                    f"{request.name} reads the GROMACS energy file, which a {engine} run "
                    "does not have. Run this study on GROMACS, or read series.csv."
                )
            args += [item.flag, str(home / "run.edr")]
        elif not item.optional and item.default:
            # One tool may read what another wrote, such as eigenvec.trr from covar.
            earlier = sorted((folder / "tools").glob(f"[0-9]*/{item.default}"))
            if not earlier:
                raise ValueError(
                    f"{request.name} needs {item.default} for {item.flag}. Run the tool "
                    "that writes it first."
                )
            args += [item.flag, str(earlier[-1])]
    outputs = [x for x in options(request.name) if x.kind == "output"]
    if not any(x.flag in given or not x.optional and ".xvg" in x.types for x in outputs):
        # Some tools write no graph unless it is asked for by name.
        args += next(([x.flag] for x in outputs if ".xvg" in x.types), [])
    return args


def _next(parent: Path, name: str) -> Path:
    numbers = [int(p.name[:3]) for p in parent.iterdir() if _NUMBERED.fullmatch(p.name)]
    path = parent / f"{max(numbers, default=0) + 1:03d}-{name}"
    path.mkdir()
    return path


def analyze(
    request: Request, setup: Setup, engine: str, folder: Path, stop: Event | None = None
) -> ToolRun:
    """Run one GROMACS tool on the last stage of a finished run of any engine."""
    (gmx,) = find("GROMACS")
    folder = folder.resolve()
    home = prepare(setup, engine, folder, stop)
    extra = _attach(request, home, folder, engine)
    here = _next(folder / "tools", request.name)
    # Files from the study folder or an earlier tool are found by their plain name.
    args = [gmx, "-quiet", request.name, *extra, *request.options]
    answers = "".join(f"{x}\n" for x in request.groups)
    try:
        _run("GROMACS", args, here, "screen.txt", stop, answers)
    except RuntimeError as exc:
        text = native_text(here / "screen.txt")
        if re.search(r"Select (a )?group|Cannot read from input|Not enough", text):
            names = ", ".join(groups_of(setup))
            raise RuntimeError(
                f"{request.name} asks for {max(1, len(request.groups) + 1)} or more groups. "
                f"Write them in order after groups:. This study has {names}."
            ) from None
        raise RuntimeError(f"{request.name}: {exc}") from None
    return _collect(request, engine, home, here, args)


def _collect(
    request: Request, engine: str, home: Path, here: Path, args: list[str]
) -> ToolRun:
    made = sorted(p.name for p in here.iterdir() if p.name != "screen.txt")
    plots = tuple(p for n in made if n.endswith(".xvg") for p in read_xvg(here / n))
    # gmx msd writes the diffusion coefficient into the legend of its graph.
    told = [n for p in plots for n in p.names if re.search(r"\] = -?\d", n)]
    lines = [" ".join(x.split()) for x in told] + _reported(here, made)
    record = dict(
        tool=request.name,
        request=request.text(),
        engine=engine,
        command=args,
        groups=request.groups,
        finished_at=datetime.now(UTC).isoformat(),
        inputs={p.name: _digest(p) for p in sorted(home.iterdir()) if p.is_file()},
        files={n: _digest(here / n) for n in made},
        reported=lines,
        checked=False,
        note="Calculated by GROMACS. Kidepolku passed the files and did not check it.",
    )
    (here / "tool.json").write_text(
        json.dumps(record, indent=1, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return ToolRun(request.name, here, tuple(args), plots, tuple(made), tuple(lines))


def _digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _reported(here: Path, made: Sequence[str]) -> list[str]:
    """Keep the lines in which a tool states a result, such as 'Epsilon = 71.2'."""
    found = []
    for line in re.split(r"[\r\n]+", native_text(here / "screen.txt")):
        if re.search(r"Reading|Last |Analyzed|Selected|VERSION|https?:|rcoulomb", line):
            continue
        value = re.fullmatch(r"\s*\S[^=]{0,50}?\s+=\s+-?\d.*", line)
        # The table of gmx energy ends each row with the unit in brackets.
        row = re.fullmatch(r"\S.*?\s{2,}-?\d\S*(\s+\S+){3}\s+\(.+\)", line)
        # A count of zero acceptors explains an empty result better than the result does.
        if value or row or re.match(r"Selection '.+' has \d+", line):
            found.append(line)
    for name in made:
        if name.endswith(".xvg"):
            head = native_text(here / name)[:20_000].splitlines()
            pattern = r"#\s+[A-Z]\S*\[.*\]\s*=\s*-?\d.*"
            found += [x[1:] for x in head if re.fullmatch(pattern, x)]
    return list(dict.fromkeys(" ".join(x.split())[:200] for x in found))[-12:]


def read_xvg(path: Path) -> list[Plot]:
    """Read a GROMACS graph. Sets divided by '&' become graphs of their own."""
    title = x = y = ""
    names: dict[int, str] = {}
    sets: list[list[list[float]]] = [[]]
    for line in native_text(path).splitlines():
        if match := re.match(r'@\s*(title|xaxis|yaxis)\s+(?:label\s+)?"(.*)"', line):
            title = match[2] if match[1] == "title" else title
            x = match[2] if match[1] == "xaxis" else x
            y = match[2] if match[1] == "yaxis" else y
        elif match := re.match(r'@\s*s(\d+)\s+legend\s+"(.*)"', line):
            names[int(match[1])] = _plain(match[2])
        elif line.startswith("&"):
            sets.append([])
        elif line.strip() and line[0] not in "@#":
            try:
                sets[-1].append([float(v) for v in line.split()])
            except ValueError:
                return []  # A table of names, not a graph.
    plots = []
    first = 0
    for rows in sets:
        if not rows or any(len(r) != len(rows[0]) for r in rows) or len(rows[0]) < 2:
            continue
        columns = tuple(tuple(c) for c in zip(*rows, strict=True))
        labels = tuple(
            names.get(first + i, "" if len(columns) == 2 else f"column {i + 2}")
            for i in range(len(columns) - 1)
        )
        first += len(columns) - 1
        plots.append(Plot(path.name, _plain(title), _plain(x), _plain(y), labels, columns))
    return plots


def _plain(text: str) -> str:
    """Turn the Grace codes of a label into plain text."""
    text = text.replace("\\\\", "\\")
    symbols = {r"\xm\f{}": "μ", r"\xl\f{}": "λ", r"\xD\f{}": "Δ", r"\xr\f{}": "ρ"}
    for code, sign in symbols.items():
        text = text.replace(code, sign)
    text = re.sub(r"\\S(-?\d+)\\N", r"^\1", text)
    text = re.sub(r"[\\/]s([^\\/]*)[\\/]N", r"_\1", text)
    return re.sub(r"\\(x|f\{[^}]*\}|[a-zA-Z0-9])", "", text).strip()


# Any program of any engine


def program(name: str) -> list[str]:
    """Return the command that starts a program or a GROMACS tool."""
    from ._catalogue import tools

    plain = {
        "lmp": "LAMMPS",
        "gmx": "GROMACS",
    }
    if name in plain:
        return list(find(plain[name]))
    if any(t.name == name for t in tools("GROMACS") if t.kind == "command"):
        return [*find("GROMACS"), name]
    allowed = ("cp2k", "xtb", "psi4", "nwchem", "mopac", "dftb+", "orca")
    if name not in allowed and not name.endswith(".x"):
        raise ValueError(
            f"{name}: not a program of an engine. Use a GROMACS tool, lmp, "
            f"{', '.join(allowed)} or a Quantum ESPRESSO program such as pw.x."
        )
    if name == "orca":
        from .orca import ORCA

        return [str(ORCA().require())]
    path = shutil.which(name)
    if path is None:
        raise FileNotFoundError(f"{name} was not found. Install its engine first.")
    return [path]


def passthrough(name: str, args: Sequence[str], folder: Path) -> tuple[int, Path]:
    """Run a program in this folder as a terminal would, and keep a record of it."""
    command = [*program(name), *args]
    before = {p.name: p.stat().st_mtime_ns for p in folder.iterdir() if p.is_file()}
    start = time.monotonic()
    sys.stdout.flush()
    code = subprocess.run(command, cwd=folder).returncode
    made = {
        p.name: _digest(p)
        for p in sorted(folder.iterdir())
        if p.is_file() and before.get(p.name) != p.stat().st_mtime_ns
    }
    records = folder / "kidepolku-tools"
    records.mkdir(exist_ok=True)
    path = _record(records, name)
    data = dict(
        program=name,
        command=command,
        exit_code=code,
        seconds=round(time.monotonic() - start, 3),
        finished_at=datetime.now(UTC).isoformat(),
        inputs={a: _digest(folder / a) for a in args if (folder / a).is_file()},
        files=made,
        checked=False,
    )
    path.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8")
    return code, path


def _record(folder: Path, name: str) -> Path:
    numbers = [int(p.name[:3]) for p in folder.glob("[0-9][0-9][0-9]-*.json")]
    clean = re.sub(r"[^A-Za-z0-9_-]", "-", name)
    return folder / f"{max(numbers, default=0) + 1:03d}-{clean}.json"
