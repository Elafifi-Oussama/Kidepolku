"""Simple fluid studies in Studio, using the same words as a .study file."""

from __future__ import annotations

import csv
import json
import math
import os
import re
import secrets
import statistics
import time
from concurrent.futures import Future, ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from threading import Event, Lock
from typing import Any

from .._discovery import engines
from .._fluid import Stopped
from ..fluids import MODELS
from ..study import FLUID, KINDS, Study, StudyRun

Data = dict[str, Any]
_FOLDER = re.compile(r"[0-9]{3,6}")
_POINTS = 240
_LIMIT = 256 * 1024**2
_WORDS = frozenset(
    (
        "substance",
        "model",
        "atoms",
        "density",
        "ensemble",
        "temperature",
        "pressure",
        "timestep",
        "time",
        "equilibrate",
        "seed",
        "engine",
        "cores",
    )
)


@dataclass
class _Job:
    """One started study and the switch that ends it."""

    study: Study
    future: Future[StudyRun]
    stop: Event = field(default_factory=Event)
    started: float = field(default_factory=time.monotonic)


def _plot(path: Path) -> Data:
    """Average a long series into a few hundred blocks for display."""
    if path.is_symlink() or path.stat().st_size > _LIMIT:
        raise ValueError("The series is too large to plot. Open series.csv directly.")
    with path.open(newline="", encoding="utf-8") as stream:
        rows = csv.reader(stream)
        names = next(rows)
        columns: list[list[float]] = [[] for _ in names]
        for row in rows:
            for column, value in zip(columns, row, strict=True):
                column.append(float(value))
    size = max(1, math.ceil(len(columns[0]) / _POINTS))
    blocks = {
        name: [statistics.fmean(column[i : i + size]) for i in range(0, len(column), size)]
        for name, column in zip(names, columns, strict=True)
        if name != "step"
    }
    return dict(samples_per_point=size, columns=blocks)


def _rdf(path: Path) -> Data | None:
    if path.is_symlink() or not path.is_file() or path.stat().st_size > 1024**2:
        return None
    with path.open(newline="", encoding="ascii") as stream:
        rows = [[float(x) for x in row] for row in list(csv.reader(stream))[1:]]
    return dict(r=[r for r, _ in rows], g=[g for _, g in rows])


def _open(root: Path, name: object) -> Data:
    """Load one finished study. The browser supplies a number, never a path."""
    if not isinstance(name, str) or not _FOLDER.fullmatch(name):
        raise ValueError("Choose a saved fluid study.")
    folder = root / name
    record = folder / "results.json"
    if folder.is_symlink() or record.is_symlink() or not record.is_file():
        raise ValueError("This fluid study did not finish. Inspect its folder.")
    if record.stat().st_size > 1024**2:
        raise ValueError("Unsupported result file.")
    data: Data = json.loads(record.read_text(encoding="utf-8"))
    plots = {}
    for result in data["results"]:
        engine = result["engine"]
        if engine not in FLUID:
            raise ValueError("Unknown engine in this result.")
        plots[engine] = dict(
            series=_plot(folder / engine / "series.csv"),
            rdf=_rdf(folder / engine / "rdf.csv"),
        )
    text = (folder / "request.study").read_text(encoding="utf-8")
    words = Study.parse(text).words
    return dict(id=name, folder=str(folder), text=text, words=words, plots=plots, **data)


class FluidStudies:
    """Review, run, stop and reopen fluid studies for one Studio session."""

    def __init__(self, root: Path) -> None:
        self.root = root / "fluids"
        self.lock = Lock()
        self.pending: dict[str, Study] = {}
        self.jobs: dict[str, _Job] = {}

    @property
    def active(self) -> bool:
        """Report whether a fluid study is using the computer."""
        with self.lock:
            return any(not job.future.done() for job in self.jobs.values())

    def stop_all(self) -> None:
        """End running studies when Studio closes."""
        with self.lock:
            for job in self.jobs.values():
                job.stop.set()

    def dispatch(self, action: str, data: Data, pool: ThreadPoolExecutor) -> Data:
        """Route the fluid requests. Only fluid-run starts an engine."""
        if action == "fluid-options" and not data:
            found = {x.name: x.detected for x in engines()}
            return dict(
                models=[
                    dict(substance=m.substance, model=m.model, source=m.source)
                    for m in MODELS
                ],
                engines={name: found[name] for name in FLUID},
                cores=len(os.sched_getaffinity(0))
                if hasattr(os, "sched_getaffinity")
                else os.cpu_count() or 1,
                saved=self._saved(),
            )
        if action == "fluid-review":
            return self._review(data)
        if action == "fluid-run":
            return self._start(data, pool)
        if action == "fluid-open" and set(data) == {"id"}:
            return _open(self.root, data["id"])
        if action in ("fluid-result", "fluid-stop") and set(data) == {"job"}:
            with self.lock:
                job = self.jobs.get(data["job"]) if isinstance(data["job"], str) else None
            if job is None:
                raise ValueError("Unknown fluid study in this session.")
            if action == "fluid-stop":
                job.stop.set()
                return {}
            return self._result(job)
        raise ValueError("Unknown fluid request.")

    def _review(self, data: Data) -> Data:
        words = data.get("words")
        if (
            set(data) != {"words"}
            or not isinstance(words, dict)
            or not set(words) <= _WORDS
            or not all(isinstance(v, str) and len(v) <= 60 for v in words.values())
        ):
            raise ValueError("Use the listed fluid settings.")
        study = Study(study=KINDS[0], **words)
        report = study.check()
        fluid = study.request()
        names = study.engines()
        missing = [x.name for x in engines() if x.name in names and not x.detected]
        ticket = secrets.token_hex(16)
        if report.ok and not missing:
            with self.lock:
                while len(self.pending) >= 8:
                    self.pending.pop(next(iter(self.pending)))
                self.pending[ticket] = study
        return dict(
            ticket=ticket if report.ok and not missing else None,
            text=study.text(),
            findings=[
                dict(severity=f.severity, message=f.message, fix=f.fix)
                for f in report.findings
            ],
            engines=names,
            missing=missing,
            side_nm=fluid.side,
            steps=fluid.steps,
        )

    def _start(self, data: Data, pool: ThreadPoolExecutor) -> Data:
        ticket = data.get("ticket")
        with self.lock:
            if set(data) != {"ticket"} or not isinstance(ticket, str):
                raise ValueError("Run only a reviewed study.")
            study = self.pending.pop(ticket, None)
            if study is None:
                raise ValueError("Check this study again before running.")
            stop = Event()
            job = _Job(study, pool.submit(study.run, output=self.root, stop=stop), stop)
            key = secrets.token_hex(8)
            self.jobs[key] = job
        return dict(job=key)

    def _result(self, job: _Job) -> Data:
        if not job.future.done():
            return dict(running=True, seconds=round(time.monotonic() - job.started))
        try:
            run = job.future.result()
        except Stopped as exc:
            return dict(stopped=True, message=str(exc))
        return _open(self.root, run.directory.name)

    def _saved(self) -> list[Data]:
        rows: list[Data] = []
        if not self.root.is_dir():
            return rows
        for folder in sorted(self.root.iterdir(), reverse=True):
            if not _FOLDER.fullmatch(folder.name) or folder.is_symlink():
                continue
            try:
                if not (folder / "results.json").is_file():
                    continue
                words = Study.read(folder / "request.study").words
            except (ValueError, OSError):
                continue
            rows.append(
                dict(
                    id=folder.name,
                    title=f"{words['substance'].capitalize()}, {words['ensemble']}, "
                    f"{words['temperature']}, {words['time']}, {words['engine']}",
                )
            )
            if len(rows) == 50:
                break
        return rows
