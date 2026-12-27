"""Loopback-only desktop session. No arbitrary files, commands or remote jobs."""

from __future__ import annotations

import gzip
import json
import secrets
import signal
import webbrowser
from concurrent.futures import Future, ThreadPoolExecutor
from dataclasses import asdict
from datetime import UTC, datetime
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Lock
from typing import Any, cast

from .._geometries import template
from ..bio import ProteinComplex
from ..bio._cache import DownloadPause, NoMatches
from ..bio._graph import chemistry
from ..bio._pubchem import prepare
from ..bio.search import CompoundSearch, _suggest_names
from ..complex_md import ComplexRun
from ..docking import DockingResult
from ..ligand_preparation import PreparedLigand
from ..xtb import ALPB_SOLVENTS
from ._analysis import analyze
from ._conformer import build_conformer, conformer_options
from ._databases import discover, identify, inspect_record
from ._docking import complex_dynamics, docking, remember
from ._engines import argon_check, argon_inputs, engine_inventory
from ._fluids import FluidStudies
from ._geometry import LocalGeometry, geometry, import_file, move_atom
from ._history import history, reopen
from ._language import LanguageStudies
from ._ligand import ligand_preparation
from ._peptide import PeptideReviews, recorded_startup
from ._pocket import pocket_report
from ._preparation import protein_preparation
from ._projects import Projects, restore, snapshot
from ._protein_water import WaterReviews
from ._results import listing
from ._science import (
    Candidate,
    Data,
    Plan,
    _integer,
    _sample_pages,
    card,
    lookup,
    prepare_plan,
    providers,
)
from ._simulate import Simulate
from ._stability import stability
from ._toolbox import Toolbox
from ._water_protocol import protocol_file, review_solution

_ASSETS = {
    "/": ("index.html", "text/html"),
    "/style.css": ("style.css", "text/css"),
    "/classroom.js": ("classroom.js", "text/javascript"),
    "/classroom-ui.js": ("classroom-ui.js", "text/javascript"),
    "/learn.js": ("learn.js", "text/javascript"),
    "/3Dmol.js": ("3Dmol.js.gz", "text/javascript"),
    "/THIRD_PARTY.txt": ("THIRD_PARTY.txt", "text/plain"),
    "/gromacs.js": ("gromacs.js", "text/javascript"),
    "/engines.js": ("engines.js", "text/javascript"),
    "/fluids.js": ("fluids.js", "text/javascript"),
    "/home": ("index.html", "text/html"),
    "/language.js": ("language.js", "text/javascript"),
    "/toolbox.js": ("toolbox.js", "text/javascript"),
    "/boxview.js": ("boxview.js", "text/javascript"),
    "/home.js": ("home.js", "text/javascript"),
    "/simulate.js": ("simulate.js", "text/javascript"),
    "/results.js": ("results.js", "text/javascript"),
    "/arabic.js": ("arabic.js", "text/javascript"),
    "/water-protocol.js": ("water-protocol.js", "text/javascript"),
    "/water-bridges.js": ("water-bridges.js", "text/javascript"),
    "/interaction-map.js": ("interaction-map.js", "text/javascript"),
    "/interaction-replicas.js": ("interaction-replicas.js", "text/javascript"),
    "/ligand-stability.js": ("ligand-stability.js", "text/javascript"),
    "/pocket-dynamics.js": ("pocket-dynamics.js", "text/javascript"),
    "/stability.js": ("stability.js", "text/javascript"),
    "/modes.js": ("modes.js", "text/javascript"),
    "/databases.js": ("databases.js", "text/javascript"),
    "/complex.js": ("complex.js", "text/javascript"),
    "/docking.js": ("docking.js", "text/javascript"),
    "/ligand.js": ("ligand.js", "text/javascript"),
    "/protein-water.js": ("protein-water.js", "text/javascript"),
    "/protein-stability.js": ("protein-stability.js", "text/javascript"),
    "/preparation.js": ("preparation.js", "text/javascript"),
    "/pocket.js": ("pocket.js", "text/javascript"),
    "/explorer.js": ("explorer.js", "text/javascript"),
    "/protein.js": ("protein.js", "text/javascript"),
    "/structure.js": ("structure.js", "text/javascript"),
    "/analysis.js": ("analysis.js", "text/javascript"),
    "/comparison.js": ("comparison.js", "text/javascript"),
    "/projects.js": ("projects.js", "text/javascript"),
    "/studio.js": ("studio.js", "text/javascript"),
    "/viewer.js": ("viewer.js", "text/javascript"),
}


class Session:
    """Hold only known candidate pages, one-use reviews and local job handles."""

    def __init__(self, root: Path, cache: Path | None, offline: bool) -> None:
        self.root = root
        self.projects = Projects(root)
        self.cache = cache
        self.offline = offline
        self.samples: dict[str, Candidate] = {}
        self.local: dict[str, LocalGeometry] = {}
        self.records: dict[str, Candidate] = {}
        self.lock = Lock()
        self.dock_lock = Lock()
        self.check_lock = Lock()
        self.water_reviews = WaterReviews()
        self.peptide_reviews = PeptideReviews()
        self.fluids = FluidStudies(root)
        self.language = LanguageStudies(root, offline)
        self.toolbox = Toolbox(root)
        self.simulate = Simulate(self.language, cache, offline)
        self.complex_runs: dict[str, ComplexRun] = {}
        self.docked: dict[str, DockingResult] = {}
        self.dock_ligands: dict[str, PreparedLigand] = {}
        self.pool = ThreadPoolExecutor(max_workers=1)
        self.runs: dict[str, Future[Data]] = {}
        self.started: dict[str, Data] = {}
        self.pending: dict[str, Plan] = {}
        for page in _sample_pages():
            item = page.matches[0]
            self.samples[str(item.cid)] = Candidate(page, item, True)

    @property
    def _studying(self) -> bool:
        """Report whether a study from either page is using the computer."""
        return self.fluids.active or self.language.active

    def _remember(self, page: CompoundSearch) -> list[Data]:
        rows = []
        for item in page.matches:
            key = secrets.token_hex(12)
            rows.append(card(key, item))
            with self.lock:
                if len(self.records) >= 60:
                    self.records.pop(next(iter(self.records)))
                self.records[key] = Candidate(page, item)
        return rows

    def _keep(self, item: LocalGeometry) -> Data:
        key = secrets.token_hex(12)
        with self.lock:
            if len(self.local) >= 64:
                self.local.pop(next(iter(self.local)))
            self.local[key] = item
        return item.card(key)

    def _launch(self, data: Data) -> Data:
        if set(data) not in ({"ticket", "cid"}, {"ticket", "geometry"}):
            raise ValueError("Run only the reviewed settings.")
        ticket = data.get("ticket")
        with self.lock:
            if not isinstance(ticket, str) or ticket not in self.pending:
                raise ValueError("Review this calculation again before running.")
            plan = self.pending[ticket]
            if isinstance(plan.candidate, LocalGeometry):
                if data.get("geometry") != plan.preview["geometry"]["sha256"]:
                    raise ValueError("Confirm the reviewed local geometry.")
            elif type(data.get("cid")) is not int or data["cid"] != plan.candidate.hit.cid:
                raise ValueError("Confirm the reviewed CID.")
            if plan.preview["reason"]:
                raise ValueError(plan.preview["reason"])
            if (
                self.check_lock.locked()
                or self._studying
                or any(not task.done() for task in self.runs.values())
            ):
                raise ValueError("Another local run is active. Wait for it to finish.")
            del self.pending[ticket]
            run_id = secrets.token_hex(8)
            candidate = plan.candidate
            self.started[run_id] = dict(
                id=run_id,
                settings=plan.settings,
                title=candidate.title
                if isinstance(candidate, LocalGeometry)
                else candidate.hit.title,
                cid=None if isinstance(candidate, LocalGeometry) else candidate.hit.cid,
                date=datetime.now(UTC).isoformat(),
            )
            self.runs[run_id] = self.pool.submit(plan.execute, self.root, run_id)
        return dict(id=run_id)

    def _review(self, plan: Plan) -> Data:
        ticket = secrets.token_hex(16)
        with self.lock:
            if len(self.pending) >= 8:
                self.pending.pop(next(iter(self.pending)))
            self.pending[ticket] = plan
        return dict(ticket=ticket, **plan.preview)

    def dispatch(self, action: str, data: Data) -> Data:
        """Route small JSON requests. Only an explicit run may launch a provider."""
        examples = {
            "analysis-example": "argon-analysis.json",
            "analysis-transport": "argon-transport.json",
            "analysis-protein": "ubiquitin.json",
        }
        if action in ("analysis-fold", "analysis-protein-tools") and not data:
            asset = (
                "protein-fold.json.gz"
                if action == "analysis-fold"
                else "protein-tools.json.gz"
            )
            with gzip.open(Path(__file__).with_name(asset)) as stream:
                tools: Data = json.load(stream)
            return tools
        if action in examples and not data:
            filename = examples[action]
            example: Data = json.loads(Path(__file__).with_name(filename).read_bytes())
            return example
        # A settings edit can supersede an in-flight read-only Vina review.
        # Neither review mutates the session or starts a provider.
        if action == "docking" and data.get("action") == "review":
            with self.lock:
                ligand_cache = self.dock_ligands.copy()
            return docking(data, self.root, ligand_cache)
        # A local PDB can supersede an automatic example review while it is in flight.
        # Neither inspection nor replay mutates the session's models or starts dynamics.
        if action == "prepare-protein" and data.get("action") in ("options", "review"):
            return protein_preparation(data)
        if action == "protein-water" and data == {"action": "example"}:
            return self.water_reviews.dispatch(data, self.root)
        if action in (
            "docking",
            "complex",
            "stability",
            "protein-water",
            "prepare-protein",
        ):
            if not self.dock_lock.acquire(blocking=False):
                raise ValueError(
                    "A local protein, docking or complex calculation is active. Wait for it to finish."
                )
            try:
                with self.lock:
                    cache = self.dock_ligands.copy()
                if action == "prepare-protein":
                    return protein_preparation(data, self.water_reviews)
                if action == "protein-water":
                    return self.water_reviews.dispatch(data, self.root)
                if action == "stability":
                    return stability(data, self.root, self.complex_runs)
                if action == "complex":
                    return complex_dynamics(data, self.root, self.docked, self.complex_runs)
                return docking(data, self.root, cache, self.docked)
            finally:
                self.dock_lock.release()
        if action.startswith(("fluid-", "language-")):
            if action in ("fluid-run", "language-run"):
                with self.lock:
                    busy = any(not task.done() for task in self.runs.values())
                if busy or self._studying or self.check_lock.locked():
                    raise ValueError("Another local run is active. Wait for it to finish.")
            pages = self.fluids if action.startswith("fluid-") else self.language
            return pages.dispatch(action, data, self.pool)
        if action.startswith("simulate-"):
            return self.simulate.dispatch(action, data, self.samples | self.records)
        if action == "results" and not data:
            return listing(self.root)
        if action.startswith("tools-"):
            if action == "tools-run" and self._studying:
                raise ValueError("Wait for the running study to finish.")
            return self.toolbox.dispatch(action, data)
        if action == "engine-inventory" and not data:
            return engine_inventory()
        if action == "argon-inputs":
            return argon_inputs(data)
        if action == "peptide-example" and not data:
            return recorded_startup()
        if action in ("argon-check", "peptide-review", "peptide-minimize", "peptide-nvt"):
            if not self.dock_lock.acquire(blocking=False):
                raise ValueError("Wait for the current local calculation to finish.")
            try:
                with self.check_lock:
                    with self.lock:
                        if self._studying or any(
                            not task.done() for task in self.runs.values()
                        ):
                            raise ValueError("Wait for the current calculation to finish.")
                    if action == "argon-check":
                        return argon_check(self.root, data)
                    return self.peptide_reviews.dispatch(self.root, action, data)
            finally:
                self.dock_lock.release()
        if action == "water-protocol":
            return protocol_file(data)
        if action == "review-solution":
            src = data.get("source")
            if not isinstance(src, dict):
                raise ValueError("Select a reviewed solute.")
            key = src.get("key")
            with self.lock:
                source = (
                    (self.samples.get(key) or self.records.get(key))
                    if isinstance(key, str)
                    else None
                )
            return self._review(review_solution(data, source, self.cache))
        if action == "prepare-ligand":
            if "key" not in data:
                result = ligand_preparation(data, None)
                with self.lock:
                    return remember(result, self.dock_ligands)
            key = data["key"]
            with self.lock:
                candidate = (
                    (self.samples.get(key) or self.records.get(key))
                    if isinstance(key, str)
                    else None
                )
            if candidate is None:
                raise ValueError("Select a current PubChem record or enter a SMILES.")
            result = ligand_preparation(data, candidate.page.choose(cid=candidate.hit.cid))
            with self.lock:
                return remember(result, self.dock_ligands)
        if action == "analysis-pocket" and not data:
            return pocket_report(ProteinComplex.example())
        if action == "analyze":
            return analyze(data)
        if action == "init":
            return dict(
                providers=providers(),
                solvents=ALPB_SOLVENTS,
                offline=self.offline,
                hints=json.loads(Path(__file__).with_name("suggestions.json").read_bytes()),
                samples=[card(k, v.hit) for k, v in self.samples.items()],
            )
        if action == "identify":
            return identify(data)
        if action == "discover":
            return discover(data, self.offline)
        if action == "database-record":
            return inspect_record(data, self.cache, self.offline)
        if action == "suggest":
            if self.offline:
                raise ValueError("Offline sessions cannot request live suggestions.")
            return dict(names=_suggest_names(data.get("prefix")))
        if action == "search":
            try:
                page = lookup(data, self.cache, self.offline)
            except DownloadPause as pause:
                return dict(wait=pause.seconds, deferred=not pause.sent)
            except NoMatches:
                return dict(rows=[], total=0, page=1, pages=1)
            return dict(
                rows=self._remember(page),
                total=page.total,
                page=page.page,
                pages=page.pages,
            )
        if action == "import":
            return self._keep(import_file(data))
        if action == "project-view":
            saved = self.projects.dispatch(action, data)
            restored = restore(saved, self.samples, self.cache)
            if isinstance(restored, LocalGeometry):
                return self._keep(restored)
            if restored.sample:
                return card(str(restored.hit.cid), restored.hit)
            return next(
                row
                for row in self._remember(restored.page)
                if row["cid"] == restored.hit.cid
            )
        if action == "projects" or (
            action.startswith("project-") and action != "project-add"
        ):
            return self.projects.dispatch(action, data)
        if action in (
            "view",
            "review",
            "edit",
            "options",
            "project-add",
            "conformers",
            "build-3d",
        ):
            key = data.get("key")
            with self.lock:
                item = (
                    (self.samples.get(key) or self.records.get(key) or self.local.get(key))
                    if isinstance(key, str)
                    else None
                )
            if not item:
                raise ValueError("Selection expired. Search for this compound again.")
            if isinstance(item, LocalGeometry) and data.get("pre_optimize") is not None:
                raise ValueError(
                    "Use the existing local coordinates or prepare a new model."
                )
            if action in ("conformers", "build-3d"):
                if not isinstance(item, Candidate):
                    raise ValueError("Choose a PubChem record to prepare a new conformer.")
                if action == "conformers":
                    return conformer_options(item, data)
                return self._keep(build_conformer(item, data))
            if action == "project-add":
                return self.projects.dispatch(
                    action,
                    dict(id=data.get("id"), revision=data.get("revision")),
                    snapshot(item, data),
                )
            if action == "options":
                if isinstance(item, LocalGeometry):
                    molecule = item.molecule
                else:
                    seed = _integer(data.get("seed"), 1, 2147483645, "Seed")
                    molecule, _ = prepare(
                        item.ligand(),
                        item.hit.cid,
                        0,
                        seed,
                        pre_optimize=data.get("pre_optimize"),
                    )
                if data.get("geometry") != geometry(molecule)["sha256"]:
                    raise ValueError("Geometry changed. Reload the selected structure.")
                task = data.get("task", "")
                if "solvent" in data:
                    if task not in ("point", "optimize"):
                        raise ValueError(
                            "Implicit ALPB solvent requires energy or optimization."
                        )
                    solvated = molecule.quantum(
                        method="GFN2-xTB", charge=0, multiplicity=1
                    ).in_solvent(data["solvent"])
                    choices = tuple(
                        x for x in solvated.engines_for(task) if x.engine == "XTB"
                    )
                else:
                    choices = molecule.engines_for(task)
                if len(molecule.atoms) > 64:
                    choices = tuple(
                        x
                        for x in choices
                        if x.engine == "XTB" and task in ("point", "optimize")
                    )
                return dict(options=[asdict(x) for x in choices])
            if action in ("view", "edit"):
                view = (
                    item.preview()
                    if isinstance(item, LocalGeometry)
                    else item.preview(
                        _integer(data.get("seed"), 1, 2147483645, "Seed"),
                        data.get("pre_optimize"),
                    )
                )
                if action == "edit":
                    return self._keep(move_atom(view, data))
                return view
            return self._review(prepare_plan(item, data, self.cache))
        if action == "review-water":
            if set(data) != {"basis"} or data["basis"] not in ("STO-3G", "6-31G"):
                raise ValueError("Choose STO-3G or 6-31G for the Classroom water exercise.")
            # Never include assignment content, responses or learner identifiers.
            water = LocalGeometry(
                template("water"), dict(origin="Classroom water", unit="nm", edits=[])
            )
            request = dict(
                settings=dict(
                    kind="frequencies", engine="PySCF", method="RHF", basis=data["basis"]
                ),
                geometry=geometry(water.molecule)["sha256"],
            )
            return self._review(prepare_plan(water, request, self.cache))
        if action == "run":
            return self._launch(data)
        if action == "history":
            if data:
                raise ValueError("History uses only the configured output folder.")
            with self.lock:
                active = []
                for key, task in self.runs.items():
                    if not task.done():
                        active.append(dict(**self.started[key], state="running"))
                    elif task.exception() is not None:
                        active.append(dict(**self.started[key], state="failed"))
            return history(self.root, active)
        if action == "reopen":
            if set(data) != {"id"}:
                raise ValueError("Choose only a saved run ID.")
            return reopen(self.root, data["id"])
        if action == "result":
            key = data.get("id")
            with self.lock:
                job = self.runs.get(key) if isinstance(key, str) else None
            if job is None:
                raise ValueError("Unknown run in this session.")
            if not job.done():
                return dict(running=True)
            return job.result()
        raise ValueError("Unknown Studio operation.")


class _Handler(BaseHTTPRequestHandler):
    # Another local account must not hold a thread open by sending nothing.
    timeout = 30

    def log_message(self, format: str, *args: Any) -> None:
        # Keep browser queries and credentials out of the terminal.
        pass

    @property
    def _host(self) -> Studio:
        return cast(Studio, self.server)

    def _reply(self, status: int, body: bytes, mime: str = "application/json") -> None:
        self.send_response(status)
        self.send_header("Content-Type", mime + "; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Cross-Origin-Resource-Policy", "same-origin")
        self.send_header(
            "Content-Security-Policy",
            "default-src 'none'; script-src 'self'; style-src 'self'; img-src data:; "
            "connect-src 'self'; base-uri 'none'; form-action 'none'; frame-ancestors 'none'",
        )
        self.end_headers()
        self.wfile.write(body)

    def _valid_host(self) -> bool:
        return self.headers.get_all("Host") == [self._host.address]

    def _discard_small_body(self) -> bool:
        # A late, unread body can reset the socket while a large asset is being sent.
        lengths = self.headers.get_all("Content-Length", ["0"])
        length = lengths[0]
        if (
            len(lengths) != 1
            or "Transfer-Encoding" in self.headers
            or not length.isascii()
            or not length.isdecimal()
            or len(length) > 4
            or int(length) > 8192
        ):
            return False
        if not int(length):
            return True
        previous = self.connection.gettimeout()
        try:
            self.connection.settimeout(2)
            return len(self.rfile.read(int(length))) == int(length)
        except OSError:
            return False
        finally:
            self.connection.settimeout(previous)

    def do_GET(self) -> None:
        """Serve the allowlisted packaged resources only."""
        if not self._discard_small_body():
            self._reply(400, b"{}")
        elif not self._valid_host():
            self._reply(403, b"{}")
        elif self.path in _ASSETS:
            name, mime = _ASSETS[self.path]
            body = Path(__file__).with_name(name).read_bytes()
            self._reply(200, gzip.decompress(body) if name.endswith(".gz") else body, mime)
        else:
            self._reply(404, b"{}")

    def do_POST(self) -> None:
        """Require a same-origin JSON call with a per-process token."""
        token = self.headers.get("X-Studio-Token", "")
        if (
            not self._valid_host()
            or self.headers.get_all("Origin") != ["http://" + self._host.address]
            or not token.isascii()
            or not secrets.compare_digest(token, self._host.token)
            or not self.path.startswith("/api/")
        ):
            self._discard_small_body()
            self._reply(
                403, b'{"error":"Open the full Studio link printed by the local command."}'
            )
            return
        limit = 8192
        if self.path in ("/api/import", "/api/project-edit"):
            limit = 24576
        elif self.path in (
            "/api/peptide-review",
            "/api/language-check",
            "/api/language-translate",
            "/api/language-effects",
            "/api/simulate-review",
        ):
            limit = 196608
        elif self.path in (
            "/api/analyze",
            "/api/prepare-protein",
            "/api/language-file",
            "/api/simulate-open",
        ):
            limit = 6 * 1024**2
        length = self.headers.get("Content-Length", "")
        if (
            self.headers.get_content_type() != "application/json"
            or "Transfer-Encoding" in self.headers
            or not length.isascii()
            or not length.isdecimal()
            or len(length) > len(str(limit))
            or not 1 <= int(length) <= limit
        ):
            self._reply(400, b'{"error":"Expected a small JSON request."}')
            return
        try:
            data = json.loads(self.rfile.read(int(length)))
            if not isinstance(data, dict):
                raise ValueError("Expected a JSON object.")
            result = self._host.session.dispatch(self.path[5:], data)
            body = json.dumps(result, allow_nan=False).encode()
        except (ValueError, RuntimeError, ImportError, OSError) as exc:
            self._reply(400, json.dumps({"error": str(exc)[:650]}).encode())
        except Exception as exc:
            self._reply(
                500,
                json.dumps(
                    {
                        "error": f"{type(exc).__name__} in the local calculation. Check the run folder and installed packages."
                    }
                ).encode(),
            )
        else:
            self._reply(200, body)


class Studio(ThreadingHTTPServer):
    """Serve a single researcher's session on IPv4 loopback."""

    def __init__(self, root: Path, cache: Path | None, offline: bool, port: int = 0):
        self.token = secrets.token_urlsafe(32)
        self.session = Session(root, cache, offline)
        super().__init__(("127.0.0.1", port), _Handler)
        self.address = f"127.0.0.1:{self.server_port}"

    def server_close(self) -> None:
        """Let an explicitly started calculation finish before exiting."""
        super().server_close()
        self.session.fluids.stop_all()
        self.session.language.stop_all()
        self.session.pool.shutdown(wait=True)


def serve(
    root: Path, cache: Path | None, offline: bool, port: int, *, browser: bool = False
) -> int:
    """Print a private local URL without contacting PubChem. Open a browser on request."""
    if not 0 <= port <= 65535:
        raise ValueError("Choose a port from 0 to 65535.")
    try:
        chemistry()
    except RuntimeError as exc:
        raise RuntimeError("Install the rdkit extra (rdkit==2025.9.6) for Studio.") from exc
    with Studio(root, cache, offline, port) as server:
        print("Open this private URL in a browser on the same computer.")
        print(f"http://{server.address}/home#{server.token}", flush=True)
        print(f"Results are saved in {root.resolve()}. Press Ctrl+C to stop.", flush=True)
        if browser:
            webbrowser.open(f"http://{server.address}/home#{server.token}")
        # A closed terminal or a service manager sends SIGTERM. Treat it like Ctrl+C.
        previous = signal.signal(signal.SIGTERM, signal.default_int_handler)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            print("Closing Studio after any active calculation.")
        finally:
            signal.signal(signal.SIGTERM, previous)
    return 0
