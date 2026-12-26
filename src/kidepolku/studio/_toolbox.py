"""Show every tool of every engine in Studio, and run GROMACS tools on finished studies."""

from __future__ import annotations

import re
from pathlib import Path
from threading import Event, Lock, Timer
from typing import Any

from .. import _catalogue as catalogue
from .. import _tools as runner
from .._engine import native_text
from .._fluid import Stopped, find
from .._translate import groups_of
from ..study import FLUID, Study
from ._fluids import _FOLDER

Data = dict[str, Any]
_PAGE = 60
_POINTS = 600
_SECONDS = 600
_FRAMES = 60
_ATOMS = 6000


def plots(folder: Path) -> list[Data]:
    """Read the graphs of one tool folder, thinned for display."""
    found = []
    for path in sorted(folder.glob("*.xvg"))[:12]:
        if path.is_symlink() or path.stat().st_size > 20 * 1024**2:
            continue
        for plot in runner.read_xvg(path)[:6]:
            size = max(1, -(-len(plot.columns[0]) // _POINTS))
            found.append(
                dict(
                    file=plot.file,
                    title=plot.title,
                    x=plot.x,
                    y=plot.y,
                    names=plot.names[:8],
                    columns=[c[::size] for c in plot.columns[:9]],
                )
            )
    return found


class Toolbox:
    """Answer the requests of the tools page. Only tools-run starts a program."""

    def __init__(self, root: Path) -> None:
        self.root = root / "studies"
        self.lock = Lock()

    def dispatch(self, action: str, data: Data) -> Data:
        """Route one request of the page."""
        if action == "tools-shelves" and not data:
            return self._shelves()
        if action == "tools-search" and set(data) == {"text", "engine", "topic", "start"}:
            return self._search(data)
        if action == "tools-about" and set(data) == {"engine", "kind", "name"}:
            return self._about(data)
        if action == "tools-run" and set(data) == {
            "study",
            "engine",
            "name",
            "options",
            "groups",
        }:
            return self._run(data)
        if action == "tools-frames" and set(data) == {"study", "engine"}:
            return self._frames(data)
        raise ValueError("Unknown request for the tools page.")

    def _shelves(self) -> Data:
        rows = []
        for engine in catalogue.ENGINES:
            shelf = catalogue.shelf(engine)
            rows.append(
                dict(
                    engine=engine,
                    installed=shelf.installed,
                    version=shelf.version,
                    count=len(shelf.tools),
                    checked=sum(t.route == "word" for t in shelf.tools),
                )
            )
        return dict(
            engines=rows,
            topics=[
                dict(id=t["id"], en=t["en"], ar=t["ar"], count=len(t["tools"]))
                for t in catalogue.topics()
            ],
            studies=self._studies(),
        )

    def _studies(self) -> list[Data]:
        rows: list[Data] = []
        if not self.root.is_dir():
            return rows
        for folder in sorted(self.root.iterdir(), reverse=True):
            if not _FOLDER.fullmatch(folder.name) or folder.is_symlink():
                continue
            request = folder / "request.study"
            engines = [e for e in FLUID if (folder / e / "trajectory.xyz").is_file()]
            if not engines or not request.is_file():
                continue
            try:
                study = Study.read(request)
                if study.kind != "simulation":
                    continue
                groups = list(groups_of(study.setup()))
            except (ValueError, OSError):
                continue
            title = " + ".join(f"{n} {k.name}" for k, n in study.setup().contents)
            rows.append(
                dict(id=folder.name, title=title[:120], engines=engines, groups=groups)
            )
            if len(rows) == 20:
                break
        return rows

    def _search(self, data: Data) -> Data:
        text, engine, topic, start = (data[k] for k in ("text", "engine", "topic", "start"))
        if not isinstance(text, str) or len(text) > 80 or type(start) is not int:
            raise ValueError("Search with at most 80 characters.")
        if engine not in ("", *catalogue.ENGINES) or not 0 <= start < 10_000:
            raise ValueError("Unknown engine.")
        if topic:
            wanted = next((t for t in catalogue.topics() if t["id"] == topic), None)
            if wanted is None:
                raise ValueError("Unknown topic.")
            known = {(t.engine, t.kind, t.name): t for t in catalogue.tools()}
            keys = [tuple(x) for x in wanted["tools"]]
            rows = tuple(known[k] for k in keys if k in known)
            if engine:
                rows = tuple(t for t in rows if t.engine == engine)
        else:
            rows = catalogue.search(text, engine or None)
        return dict(
            total=len(rows),
            rows=[
                dict(
                    engine=t.engine,
                    kind=t.kind,
                    name=t.name,
                    summary=t.summary,
                    route=t.route,
                    words=t.words,
                    manual=t.manual,
                    installed=catalogue.shelf(t.engine).installed,
                )
                for t in rows[start : start + _PAGE]
            ],
        )

    def _about(self, data: Data) -> Data:
        found = [
            t
            for t in catalogue.tools()
            if (t.engine, t.kind, t.name) == (data["engine"], data["kind"], data["name"])
        ]
        if not found:
            raise ValueError("Unknown tool.")
        tool = found[0]
        about: Data = dict(text="", options=[], runs=False)
        if tool.engine == "GROMACS" and tool.kind == "command":
            try:
                find("GROMACS")
            except FileNotFoundError:
                return about
            about["text"] = runner.describe(tool.name)
            about["options"] = [
                dict(flag=o.flag, about=o.about, default=o.default, kind=o.kind)
                for o in runner.options(tool.name)
            ]
            about["runs"] = tool.route == "program"
        return about

    def _place(self, data: Data) -> tuple[Path, str]:
        name, engine = data["study"], data["engine"]
        if not isinstance(name, str) or not _FOLDER.fullmatch(name) or engine not in FLUID:
            raise ValueError("Choose a finished study and one of its engines.")
        folder = self.root / name / engine
        if folder.is_symlink() or not (folder / "trajectory.xyz").is_file():
            raise ValueError(f"{engine} has no finished run in this study.")
        return folder, engine

    def _run(self, data: Data) -> Data:
        folder, engine = self._place(data)
        texts = [data[k] for k in ("name", "options", "groups")]
        if not all(isinstance(x, str) and len(x) <= 500 for x in texts):
            raise ValueError("Write shorter options.")
        request = runner.checked(
            runner.Request(texts[0], runner.split(texts[1]), runner.split(texts[2]))
        )
        if not self.lock.acquire(blocking=False):
            raise ValueError("Another tool is running. Wait for it to finish.")
        stop = Event()
        timer = Timer(_SECONDS, stop.set)
        timer.daemon = True
        timer.start()
        try:
            study = Study.read(folder.parent / "request.study")
            run = runner.analyze(request, study.setup(), engine, folder, stop)
        except Stopped as exc:
            raise ValueError(f"The tool took more than ten minutes. {exc}") from None
        finally:
            timer.cancel()
            self.lock.release()
        screen = native_text(run.directory / "screen.txt")
        plain = [x for x in re.split(r"[\r\n]+", screen) if not x.startswith("Reading ")]
        return dict(
            name=run.name,
            engine=engine,
            lines=run.lines,
            plots=plots(run.directory),
            files=run.files,
            folder=str(run.directory),
            command=" ".join(["gmx", *run.command[2:]]),
            screen="\n".join(plain)[-8000:],
            line=request.text(),
        )

    def _frames(self, data: Data) -> Data:
        """Return structures of the whole run for the 3D view."""
        folder, _ = self._place(data)
        path = folder / "trajectory.xyz"
        with path.open(encoding="ascii") as stream:
            count = int(next(stream))
        if count > _ATOMS:
            raise ValueError(
                f"The view shows up to {_ATOMS} atoms. Open trajectory.xyz in {folder} with "
                "OVITO or VMD."
            )
        total = sum(1 for _ in path.open(encoding="ascii")) // (count + 2)
        step = max(1, -(-total // _FRAMES))
        frames, times, box = [], [], []
        with path.open(encoding="ascii") as stream:
            for number in range(total):
                rows = [next(stream) for _ in range(count + 2)]
                if number % step:
                    continue
                cell = re.search(r'Lattice="([^"]+)"', rows[1])
                now = re.search(r"stage=(\S+) step=\d+ time_ps=(\S+)", rows[1])
                sides = [float(v) for v in cell[1].split()] if cell else [0.0] * 9
                box.append([sides[0], sides[4], sides[8]])
                times.append(f"{now[1]} {now[2]} ps" if now else "")
                frames.append(f"{count}\n\n" + "".join(rows[2:]))
        return dict(frames=frames, times=times, box=box, atoms=count, total=total)


def attach(data: Data, folder: Path) -> Data:
    """Add the graphs of the tools that ran with a study."""
    for result in data["results"]:
        for tool in result.get("tools", []):
            here = folder / str(result["engine"]) / "tools" / Path(tool["folder"]).name
            if here.is_dir() and not here.is_symlink():
                tool["plots"] = plots(here)
    return data
