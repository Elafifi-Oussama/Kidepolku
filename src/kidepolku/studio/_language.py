"""Write, check, translate and run the study language in Studio."""

from __future__ import annotations

import csv
import json
import math
import re
import secrets
import statistics
import time
from concurrent.futures import Future, ThreadPoolExecutor
from dataclasses import asdict
from pathlib import Path
from threading import Event, Lock
from typing import Any

from .._discovery import engines
from .._effect import FOLDER as EFFECTS
from .._effect import Effect
from .._fluid import Stopped
from ..engine_choice import BACKENDS
from ..study import FLUID, KINDS, TEMPLATES, Study, StudyRun, words
from ._fluids import _FOLDER, _LIMIT, _POINTS, _Job, _rdf
from ._results import finished
from ._toolbox import attach

Data = dict[str, Any]
_TEXT = 60_000  # characters in one study
_SHOWN = 200_000  # characters of one native file sent to the browser
_FILE = 2 * 1024**2  # bytes of one uploaded input file
_VIEW = 6 * 1024**2  # characters of one structure sent to the browser
# The second row holds parameters of potentials that native LAMMPS lines read.
_KEPT = (
    *(".xyz", ".sdf", ".mol", ".pdb", ".nw"),
    *(".tersoff", ".sw", ".table", ".eam", ".alloy", ".fs", ".meam", ".dat", ".txt"),
)
_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9 _.+-]{0,79}")
_READ = ("molecule", "structure", "coordinates", "basis")


def _series(path: Path) -> Data | None:
    """Join the stages of one run on a common time axis, averaged for display."""
    if path.is_symlink() or not path.is_file() or path.stat().st_size > _LIMIT:
        return None
    with path.open(newline="", encoding="utf-8") as stream:
        rows = csv.reader(stream)
        names = next(rows)
        table = [row for row in rows if len(row) == len(names)]
    if not table:
        return None
    if "stage" not in names:
        names, table = ["stage", *names], [["", *row] for row in table]
    time_at = names.index("time_ps")
    kept = [i for i, n in enumerate(names) if n not in ("stage", "step", "time_ps")]
    stages: list[Data] = []
    offset = last = 0.0
    for row in table:
        now = float(row[time_at])
        if not stages or stages[-1]["name"] != row[0] or now < last:
            offset += last
            stages.append(dict(name=row[0], start=offset, rows=[]))
        last = now
        stages[-1]["rows"].append([offset + now, *(float(row[i]) for i in kept)])
    size = max(1, math.ceil(len(table) / _POINTS))
    columns: list[list[float]] = [[] for _ in range(len(kept) + 1)]
    for stage in stages:
        values = stage.pop("rows")
        for i in range(0, len(values), size):
            for column, part in zip(
                columns, zip(*values[i : i + size], strict=True), strict=True
            ):
                column.append(statistics.fmean(part))
    named = dict(zip(["time_ps", *(names[i] for i in kept)], columns, strict=True))
    return dict(samples_per_point=size, columns=named, stages=stages)


_WATER = ("HOH", "WAT", "SOL", "TIP", "TP3", "SPC")


def _start_view(path: Path) -> Data | None:
    """Read the starting structure for a ribbon. Water would only hide it."""
    if path.is_symlink() or not path.is_file() or path.stat().st_size > _LIMIT:
        return None
    kept: list[str] = []
    water: set[str] = set()
    with path.open(encoding="ascii", errors="replace") as stream:
        for line in stream:
            if line.startswith(("ATOM", "HETATM")):
                if line[17:20].strip() in _WATER:
                    water.add(line[17:27])
                else:
                    kept.append(line)
            elif line.startswith("TER"):
                kept.append(line)
            elif line.startswith("ENDMDL"):
                break
    if not any(line.startswith(("ATOM", "HETATM")) for line in kept):
        return None
    text = "".join(kept)
    if len(text) > _VIEW:
        return None
    return dict(engine=path.parent.name, text=text, water=len(water))


def _open(root: Path, name: object) -> Data:
    """Load one finished study. The browser supplies a number, never a path."""
    if not isinstance(name, str) or not _FOLDER.fullmatch(name):
        raise ValueError("Choose a saved study.")
    folder = root / name
    record = folder / "results.json"
    if folder.is_symlink() or record.is_symlink() or not record.is_file():
        raise ValueError("This study did not finish. Inspect its folder.")
    if record.stat().st_size > 1024**2:
        raise ValueError("Unsupported result file.")
    data: Data = json.loads(record.read_text(encoding="utf-8"))
    plots, checks, solutes = {}, {}, {}
    effects: list[Data] = []
    start: Data | None = None
    for result in data["results"]:
        engine = result["engine"]
        if engine not in FLUID and engine not in BACKENDS:
            raise ValueError("Unknown engine in this result.")
        if series := _series(folder / engine / "series.csv"):
            plots[engine] = dict(series=series, rdf=_rdf(folder / engine / "rdf.csv"))
        if motion := _series(folder / engine / "solute.csv"):
            solutes[engine] = motion
        start = start or _start_view(folder / engine / "start.pdb")
        check = folder / engine / "verification.json"
        if check.is_file() and not check.is_symlink():
            checks[engine] = json.loads(check.read_text(encoding="utf-8"))
            last = folder / engine / "verification-end.json"
            if last.is_file() and not last.is_symlink():
                row = json.loads(last.read_text(encoding="utf-8"))
                checks[engine].append(row | dict(term="last frame"))
        effect = folder / engine / EFFECTS / "effect.json"
        if effect.is_file() and not effect.is_symlink():
            effects += json.loads(effect.read_text(encoding="utf-8"))
    text = (folder / "request.study").read_text(encoding="utf-8")
    attach(data, folder)
    shown: Data = dict(plots=plots, checks=checks, effects=effects)
    shown |= dict(solutes=solutes, start=start)
    return dict(id=name, folder=str(folder), text=text, **shown, **data)


def _effect(effect: Effect) -> Data:
    return dict(asdict(effect), ok=effect.ok, says=str(effect))


def _advance(study: Study, folder: Path, number: int, engines: int) -> Data:
    """Compare the last step in the newest file of a run with the steps it needs."""
    setup = study.setup()
    whole = sum(s.steps for s in setup.stages)
    before = 0
    stage, fraction = "prepare", 0.0
    for i, item in enumerate(setup.stages, 1):
        name = f"stage-{i}-{item.name}"
        for ending in ("csv", "log"):
            path = folder / f"{name}.{ending}"
            if not path.is_file():
                continue
            with path.open("rb") as stream:
                stream.seek(max(0, path.stat().st_size - 6000))
                text = stream.read().decode("utf-8", "replace")
            # LAMMPS and OpenMM begin a row with the step. GROMACS writes 'step time'.
            steps = re.findall(r"(?m)^ *(\d+)(?:,| +-?\d)", text)
            last = min(int(steps[-1]), item.steps) if steps else 0
            stage, fraction = item.name, (before + last) / whole
            break
        before += item.steps
    return dict(
        engine=folder.name,
        number=number,
        engines=engines,
        stage=stage,
        fraction=round(min(fraction, 0.99), 3),
    )


class LanguageStudies:
    """Hold the reviewed texts and the running jobs of one Studio session."""

    def __init__(self, root: Path, offline: bool) -> None:
        self.root = root / "studies"
        self.files = self.root / "files"
        self.offline = offline
        self.lock = Lock()
        self.pending: dict[str, Study] = {}
        self.jobs: dict[str, _Job] = {}

    @property
    def active(self) -> bool:
        """Report whether a study is using the computer."""
        with self.lock:
            return any(not job.future.done() for job in self.jobs.values())

    def stop_all(self) -> None:
        """End running studies when Studio closes."""
        with self.lock:
            for job in self.jobs.values():
                job.stop.set()

    def dispatch(self, action: str, data: Data, pool: ThreadPoolExecutor) -> Data:
        """Route the language requests. Only language-run starts a simulation."""
        if action == "language-options" and not data:
            found = {x.name: x.detected for x in engines()}
            return dict(
                kinds=KINDS,
                templates=TEMPLATES,
                words=words(),
                engines={n: found.get(n, False) for n in (*FLUID, *BACKENDS)},
                files=self._files(),
                saved=self._saved(),
            )
        if action == "language-check" and set(data) == {"text"}:
            return self._check(self._read(data["text"]))
        if action == "language-effects" and set(data) == {"text"}:
            measured = self._read(data["text"]).effects()
            return dict(effects=[_effect(e) for rows in measured.values() for e in rows])
        if action == "language-translate" and set(data) == {"text", "engine"}:
            return self._translate(self._read(data["text"]), data["engine"])
        if action == "language-file" and set(data) == {"name", "text"}:
            return self._keep(data["name"], data["text"])
        if action == "language-run" and set(data) == {"ticket"}:
            return self._start(data["ticket"], pool)
        if action == "language-open" and set(data) == {"id"}:
            return _open(self.root, data["id"])
        if action in ("language-result", "language-stop") and set(data) == {"job"}:
            with self.lock:
                job = self.jobs.get(data["job"]) if isinstance(data["job"], str) else None
            if job is None:
                raise ValueError("Unknown study in this session.")
            if action == "language-stop":
                job.stop.set()
                return {}
            return self._result(job)
        raise ValueError("Unknown language request.")

    def _read(self, text: object) -> Study:
        """Parse a text whose files can only come from the folder of this session."""
        if not isinstance(text, str) or not 0 < len(text) <= _TEXT:
            raise ValueError("Write a study with at most 60000 characters.")
        study = _Guarded.parse(text, self.files)
        if study.kind == "solution" and self.offline:
            raise ValueError("A solution study reads PubChem. This session is offline.")
        return study

    def _check(self, study: Study) -> Data:
        report = study.check()
        names: tuple[str, ...] = ()
        missing: list[str] = []
        if report.ok:
            found = {x.name: x.detected for x in engines()}
            try:
                names = study.engines()
            except ValueError as exc:
                missing = [str(exc)]
            missing += [n for n in names if not found.get(n, False)]
        ready = report.ok and bool(names) and not missing
        ticket = secrets.token_hex(16)
        if ready:
            with self.lock:
                while len(self.pending) >= 8:
                    self.pending.pop(next(iter(self.pending)))
                self.pending[ticket] = study
        return dict(
            ticket=ticket if ready else None,
            text=study.text(),
            kind=study.kind,
            native=study.kind == "simulation" and bool(study.setup().native),
            findings=[
                dict(severity=f.severity, message=f.message, fix=f.fix)
                for f in report.findings
            ],
            engines=names,
            missing=missing,
        )

    def _translate(self, study: Study, engine: object) -> Data:
        if not isinstance(engine, str):
            raise ValueError("Name one engine.")
        result = study.translate(engine)
        return dict(
            engine=result.engine,
            files=[
                dict(name=name, text=text[:_SHOWN], size=len(text))
                for name, text in result.files.items()
            ],
            commands=[" ".join(c) for c in result.commands],
            ledger=[
                dict(word=e.word, value=e.value, file=e.file, native=e.native)
                for e in result.ledger
            ],
        )

    def _keep(self, name: object, text: object) -> Data:
        """Save one input file beside the studies. Nothing is replaced."""
        if (
            not isinstance(name, str)
            or not _NAME.fullmatch(name)
            or Path(name).suffix.lower() not in _KEPT
        ):
            raise ValueError(f"Use a simple file name ending in {', '.join(_KEPT)}.")
        if not isinstance(text, str) or not 0 < len(text.encode()) <= _FILE:
            raise ValueError("Use a text file of at most 2 MB.")
        self.files.mkdir(parents=True, exist_ok=True)
        path = self.files / name
        try:
            with path.open("x", encoding="utf-8", newline="") as out:
                out.write(text)
        except FileExistsError:
            if path.is_symlink() or path.read_bytes() != text.encode():
                raise ValueError(
                    f"{name} already exists with other content. Rename your file."
                ) from None
        return dict(files=self._files())

    def _files(self) -> list[str]:
        if not self.files.is_dir():
            return []
        return sorted(
            p.name
            for p in self.files.iterdir()
            if p.suffix.lower() in _KEPT and p.is_file() and not p.is_symlink()
        )

    def _start(self, ticket: object, pool: ThreadPoolExecutor) -> Data:
        with self.lock:
            study = self.pending.pop(ticket, None) if isinstance(ticket, str) else None
            if study is None:
                raise ValueError("Check this study again before running.")
            stop = Event()
            future: Future[StudyRun] = pool.submit(study.run, output=self.root, stop=stop)
            key = secrets.token_hex(8)
            self.jobs[key] = _Job(study, future, stop)
        return dict(job=key)

    def _result(self, job: _Job) -> Data:
        if not job.future.done():
            seconds = round(time.monotonic() - job.started)
            return dict(running=True, seconds=seconds, progress=self._progress(job))
        try:
            run = job.future.result()
        except Stopped as exc:
            return dict(stopped=True, message=str(exc))
        return _open(self.root, run.directory.name)

    def _progress(self, job: _Job) -> Data | None:
        """Read how far the engine of a running simulation has come from its own files."""
        study = job.study
        if not isinstance(study, Study) or study.kind != "simulation":
            return None
        try:
            names = study.engines()
            folders = [p for p in self.root.iterdir() if _FOLDER.fullmatch(p.name)]
            root = max(folders, key=lambda p: p.name)
            begun = [n for n in names if (root / n).is_dir()]
            return _advance(study, root / begun[-1], len(begun), len(names))
        except (OSError, ValueError, IndexError):
            return None  # The run has only just started.

    def _saved(self) -> list[Data]:
        """Name the last studies in one line each, for the editor."""
        rows: list[Data] = []
        for row in finished(self.root):
            if row is None:
                continue
            what = (row["kind"], " + ".join(row["names"]), "/".join(row["engines"]))
            rows.append(dict(id=row["id"], title=", ".join(x for x in what if x)[:160]))
            if len(rows) == 50:
                break
        return rows


class _Guarded(Study):
    """A study from the browser. It can only name files that were uploaded here."""

    def __init__(self, **words: Any) -> None:
        folder: Path = words["folder"]
        named = [
            (key, str(words[key]))
            for key in _READ
            if key in words and Path(str(words[key])).suffix
        ]
        # Native lines are no words of the study. They read plain names in this folder only.
        for block in words.get("blocks", ()):
            if block.word == "molecule":
                named += [("file", b.value) for b in block.children() if b.word == "file"]
        for key, value in named:
            name = value.removeprefix(str(folder)).lstrip("/\\")
            if key == "basis" and not value.casefold().endswith(".nw"):
                continue
            path = folder / name
            if not _NAME.fullmatch(name) or path.is_symlink() or not path.is_file():
                raise ValueError(
                    f"{key}: add {Path(name).name[:80]} with the Add file button first. "
                    "Studio reads files from its own folder only."
                )
        super().__init__(**words)
