"""Inspect local providers or check trusted Python setup files."""

from __future__ import annotations

import argparse
import io
import json
import os
import runpy
import sys
from difflib import get_close_matches
from pathlib import Path
from typing import TYPE_CHECKING

from . import Experiment, Simulation, Study, __version__
from .study import KINDS

if TYPE_CHECKING:
    from ._records import Given


def _api() -> int:
    """Read one request, write one answer. Nothing else may reach standard output."""
    from contextlib import redirect_stdout

    from ._api import API, answer

    try:
        ask = json.loads(sys.stdin.buffer.read().decode("utf-8-sig"))
    except ValueError as exc:
        ask, told = None, {"api": API, "error": f"This is not JSON. {exc}"}
    with redirect_stdout(sys.stderr):
        told = answer(ask) if ask is not None else told
    text = json.dumps(told, ensure_ascii=False, allow_nan=False)
    sys.stdout.buffer.write(text.encode("utf-8") + b"\n")
    return int("error" in told)


def _study(args: argparse.Namespace) -> int:
    """Create, review, run or schedule one study file."""
    from .study import TEMPLATES, Study, job_script

    try:
        if args.command == "new":
            with args.path.open("x", encoding="utf-8", newline="\n") as out:
                out.write(TEMPLATES[args.kind])
            print(f"Saved {args.path}. Edit it, then: kidepolku run {args.path}")
            return 0
        changes: dict[str, object] = {}
        for item in getattr(args, "set", []):
            word, equals, value = item.partition("=")
            if not equals or word.strip() == "geometry":
                raise ValueError(f"Write --set word=value, not {item!r}.")
            changes[word.strip()] = value
        if getattr(args, "engine", None):
            changes["engine"] = args.engine
        study = Study.read(args.path, **changes)
        if args.command == "job":
            if args.path.parent != Path("."):
                raise ValueError("Change to the folder that holds the study file first.")
            script = job_script(
                args.path.name,
                account=args.account,
                partition=args.partition,
                time=args.time,
                setup=tuple(args.setup),
                cores=int(study.words.get("cores", "1")),
            )
            target = args.path.with_suffix(".sbatch")
            with target.open("x", encoding="utf-8", newline="\n") as out:
                out.write(script)
            print(f"Saved {target}. Review it, then: sbatch {target}")
            return 0
        if args.command == "translate":
            return _translate(study, args)
        if args.check:
            print(study.text())
            report = study.check()
            print(report)
            if not report.ok:
                return 1
            effects = [e for found in study.effects().values() for e in found]
            for effect in effects:
                print(f"{effect.engine}, {effect}")
            return 0 if all(e.ok for e in effects) else 1
        run = study.run(output=args.output)
        print(run)
        print(f"Saved in {run.directory}")
        return 1 if run.failures else 0
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"Study stopped. {exc}", file=sys.stderr)
        return 2
    return 0


def _prepare(args: argparse.Namespace) -> int:
    """Review one record, save its files and write its study."""
    from . import _records as records
    from ._prepare import compose

    try:
        medium = records.surroundings(
            dict(
                water=None if args.water.casefold() == "none" else args.water,
                salt=args.salt,
                padding=args.padding,
                time=args.time,
                **({} if args.cores is None else dict(cores=args.cores)),
            )
        )
        given = _record(args)
        found = given.prepare({}, args.name and records.file_name(args.name))
        if args.set:
            chosen = records.read_choices(found.record, args.set)
            found = given.prepare(chosen, found.record["name"])
        print(records.describe(found.record))
        if not found.ok:
            print(f"\nNothing was saved. {records.next_step(found.record)}")
            return 1
        name = found.record["name"]
        text = ""
        path = args.output / f"{name}.study"
        if args.study:
            records.fits(found.record, medium)
            text = compose(found.record, medium)
            if path.exists() and path.read_text(encoding="utf-8") != text:
                raise ValueError(f"{path} already exists with other content. Use --name.")
        saved = found.save(args.output)
        if text:
            path.write_text(text, encoding="utf-8", newline="\n")
            saved.append(path)
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"Preparation stopped. {exc}", file=sys.stderr)
        return 2
    print("\nSaved " + ", ".join(str(p) for p in saved))
    if text:
        print(f"Check it with: kidepolku run {path} --check")
        print(f"Run it with:   kidepolku run {path}")
    return 0


def _record(args: argparse.Namespace) -> Given:
    """Find what the researcher named: a file, a structure or a database record."""
    from . import _records as records

    cache, offline = args.cache_dir, args.offline
    try:
        if args.smiles:
            return records.from_smiles(args.record, args.name or args.record)
        if args.cid:
            if not args.record.isascii() or not args.record.isdecimal():
                raise ValueError(
                    f"--cid: {args.record!r} is not a PubChem CID such as 2244."
                )
            return records.from_cid(int(args.record), cache, offline)
        if args.pdb:
            return records.from_rcsb(args.record, cache, offline)
        if args.alphafold:
            return records.from_alphafold(args.record, cache, offline)
    except ValueError as exc:
        if offline and "cache miss" in str(exc):
            raise ValueError(
                f"{args.record} was not read here before. Run it once without --offline."
            ) from exc
        raise
    path = Path(args.record)
    if not path.is_file():
        raise ValueError(
            f"{args.record}: no such file. For a record use --smiles, --cid, --pdb or "
            "--alphafold."
        )
    return records.from_file(path.name, path.read_bytes())


def _words(args: argparse.Namespace) -> int:
    """Explain the words of the study language in English or Arabic."""
    from .study import words

    rows = words()
    chosen = {
        w: r
        for w, r in rows.items()
        if (args.word is None or w == args.word)
        and (args.kind is None or r["kinds"] == ["*"] or args.kind in r["kinds"])
    }
    if not chosen:
        near = get_close_matches(args.word or "", rows, 1)
        hint = f" Did you mean {near[0]}?" if near else ""
        print(f"{args.word}: not a word of this study.{hint}", file=sys.stderr)
        return 2
    for word, row in chosen.items():
        print(f"{word}  ({row['example']})\n  {row[args.lang]}")
    return 0


def _tools(args: argparse.Namespace) -> int:
    """List the tools of every engine, or those that match a word."""
    from . import _catalogue as catalogue

    try:
        if args.engine:
            names = {e.casefold(): e for e in catalogue.ENGINES}
            args.engine = names.get(args.engine.casefold(), args.engine)
        text = " ".join(args.text)
        found = catalogue.search(text, args.engine)
    except ValueError as exc:
        print(exc, file=sys.stderr)
        return 2
    how = {
        "word": "written and checked by Kidepolku",
        "written": "written by Kidepolku, never compared with an independent result",
        "program": "kidepolku tool",
        "native": "native line in a study",
        "script": "Python script",
        "input": "input file of the engine",
    }
    if not text and not args.all:
        print(f"{'engine':16} {'tools':>6}  here")
        for engine in (args.engine,) if args.engine else catalogue.ENGINES:
            shelf = catalogue.shelf(engine)
            state = "installed" if shelf.installed else "not installed"
            print(f"{engine:16} {len(shelf.tools):6}  {state} {shelf.version}".rstrip())
        print(f"{'all':16} {len(found):6}")
        print("Search: kidepolku tools viscosity. Everything: kidepolku tools --all")
        return 0
    shown = found if args.all else found[:40]
    for t in shown:
        about = f"  {t.summary}" if t.summary else ""
        route = how[t.route] + (f": {t.words}" if t.words else "")
        print(f"{t.engine} · {t.kind} · {t.name}{about}\n    {route}")
    if len(found) > len(shown):
        print(f"{len(found) - len(shown)} more. Add --all or --engine.")
    if not found:
        print(f"Nothing matches {text!r}. Try a topic such as diffusion or free energy.")
    return 0 if found else 1


def _tool(args: argparse.Namespace, rest: list[str]) -> int:
    """Run a GROMACS tool on a finished run, or any engine program in this folder."""
    from . import _tools as tools

    try:
        if args.on is None:
            code, path = tools.passthrough(args.name, rest, Path.cwd())
            print(f"Finished with code {code}. Record in {path}", file=sys.stderr)
            return code
        folder: Path = args.on
        request = folder.parent / "request.study"
        if not request.is_file():
            raise ValueError(
                f"{folder}: name the engine folder of a run, such as 001/LAMMPS."
            )
        asked = tools.Request(args.name, tuple(rest), tuple(args.groups))
        study = Study.read(request)
        run = tools.analyze(
            tools.checked(asked, inside=False), study.setup(), folder.name, folder
        )
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"Tool stopped. {exc}", file=sys.stderr)
        return 2
    for line in run.lines:
        print(line)
    for plot in run.plots:
        rows = len(plot.columns[0])
        print(f"{plot.file}: {plot.title}, {plot.y} against {plot.x}, {rows} rows")
    print(f"Calculated by GROMACS, not checked by Kidepolku. Saved in {run.directory}")
    return 0


def _translate(study: Study, args: argparse.Namespace) -> int:
    """Write the native files of one or all engines and print the ledger."""
    from . import _electrons
    from ._md import write
    from .study import FLUID

    names = [study.words["engine"]]
    if names == ["all"]:
        if study.electrons() is not None:
            names = list(_electrons.ENGINES)
        elif study.kind in ("simulation", "fluid"):
            names = list(FLUID)
        else:
            raise ValueError("engine: name one engine with --engine.")
    done = 0
    for name in names:
        try:
            result = study.translate(name)
        except ValueError as exc:
            print(f"{name}: not translated. {exc}\n")
            continue
        folder = (args.output or args.path.with_suffix(".native")) / name
        folder.mkdir(parents=True)
        write(result, folder)
        done += 1
        print(f"{name} in {folder}\n{result.table()}\n")
        for command in result.commands:
            print("  $ " + " ".join(command))
        print()
    return 0 if done == len(names) else 1


def main() -> int:
    """Check a trusted script defining experiment or simulation and return a status."""
    # Windows also looks for programs in the current folder. A shared folder could hold its
    # own gmx.exe, so ask Python and Windows to use the search path alone.
    os.environ.setdefault("NoDefaultCurrentDirectoryInExePath", "1")
    for stream in (sys.stdout, sys.stderr):
        # An old Windows console must not turn a finished run into an encoding error.
        if isinstance(stream, io.TextIOWrapper):
            stream.reconfigure(errors="replace")
    parser = argparse.ArgumentParser(prog="kidepolku")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)
    doctor = commands.add_parser(
        "doctor", help="list local providers without starting any engines"
    )
    doctor.add_argument(
        "--test", action="store_true", help="start each detected engine once"
    )
    new = commands.add_parser("new", help="write a small study file to edit")
    new.add_argument(
        "kind", choices=("simulation", "fluid", "energy", "infrared", "solution", "protein")
    )
    new.add_argument("path", type=Path, help="new file such as argon.study")
    run = commands.add_parser("run", help="run a study file on an installed engine")
    run.add_argument("path", type=Path)
    run.add_argument("--engine", help="replace the engine, or use all")
    run.add_argument(
        "--set", action="append", default=[], metavar="WORD=VALUE", help="replace one word"
    )
    run.add_argument("--check", action="store_true", help="review without running")
    run.add_argument("--output", type=Path, help="folder that collects numbered runs")
    ready = commands.add_parser(
        "prepare", help="turn a molecule, salt or protein into files and a study"
    )
    ready.add_argument(
        "record", metavar="FILE_OR_ID", help="a .smi, .sdf, .mol or .pdb file"
    )
    kind = ready.add_mutually_exclusive_group()
    kind.add_argument("--smiles", action="store_true", help="the text is a SMILES")
    kind.add_argument("--cid", action="store_true", help="the text is a PubChem CID")
    kind.add_argument("--pdb", action="store_true", help="the text is an RCSB PDB ID")
    kind.add_argument(
        "--alphafold", action="store_true", help="the text is a UniProt accession"
    )
    ready.add_argument("--name", help="name of the files")
    ready.add_argument(
        "--set",
        action="append",
        default=[],
        metavar="SETTING=VALUE",
        help="answer one choice of the review, repeat as needed",
    )
    ready.add_argument("--study", action="store_true", help="write the study as well")
    ready.add_argument("--water", default="TIP3P", help="TIP3P, SPC/E, SPC or none")
    ready.add_argument("--salt", type=float, default=0.0, help="added NaCl in mol/L")
    ready.add_argument(
        "--padding", type=float, default=1.0, help="nm of water on every side"
    )
    ready.add_argument("--time", type=float, default=20.0, help="ps of the last stage")
    ready.add_argument("--cores", type=int, help="default: half of them, at most 8")
    ready.add_argument("--output", type=Path, default=Path(), help="folder for the files")
    ready.add_argument("--offline", action="store_true", help="use records read before")
    ready.add_argument("--cache-dir", type=Path)
    native = commands.add_parser(
        "translate", help="write native engine files from a study without running them"
    )
    native.add_argument("path", type=Path)
    native.add_argument("--engine", help="LAMMPS, OpenMM, GROMACS or a quantum engine")
    native.add_argument(
        "--set", action="append", default=[], metavar="WORD=VALUE", help="replace one word"
    )
    native.add_argument("--output", type=Path, help="folder for the native files")
    words = commands.add_parser("words", help="explain the words of a study file")
    words.add_argument("word", nargs="?")
    words.add_argument("--kind", choices=KINDS, help="only the words of one kind of study")
    words.add_argument("--lang", choices=("en", "ar"), default="en", help="English, Arabic")
    listed = commands.add_parser(
        "tools", help="find a tool of any engine, in English or Arabic"
    )
    listed.add_argument("text", nargs="*", help="a name or a topic such as viscosity")
    listed.add_argument("--engine", help="only this engine")
    listed.add_argument("--all", action="store_true", help="print every match")
    tool = commands.add_parser(
        "tool", help="run a GROMACS tool on any finished run, or any engine program"
    )
    tool.add_argument("name", help="such as msd, pw.x, cp2k or xtb")
    tool.add_argument("--on", type=Path, help="engine folder of a run, such as 001/LAMMPS")
    tool.add_argument(
        "--groups", nargs="+", default=[], help="answers for tools that ask for groups"
    )
    tool.epilog = "Options of the tool itself follow after --, as in: -- -sel water_O"
    job = commands.add_parser("job", help="write a Slurm script without submitting it")
    job.add_argument("path", type=Path)
    job.add_argument("--account", required=True, help="for example project_2001234")
    job.add_argument("--partition", default="small")
    job.add_argument("--time", default="01:00:00")
    job.add_argument(
        "--setup",
        action="append",
        default=[],
        help="command that loads your engines, repeat as needed",
    )
    commands.add_parser(
        "api", help="answer one JSON request on standard input, for other programs"
    )
    studio = commands.add_parser("studio", help="open the local 3D research workspace")
    studio.add_argument("--offline", action="store_true", help="never contact PubChem")
    studio.add_argument("--open", action="store_true", help="open the browser as well")
    studio.add_argument("--cache-dir", type=Path)
    studio.add_argument("--output", type=Path, default=Path("kidepolku-runs"))
    studio.add_argument(
        "--port", type=int, default=0, help="local port (default: automatic)"
    )
    search = commands.add_parser(
        "search", help="review PubChem candidates without starting a calculation"
    )
    search.add_argument("--smiles", help="exact chemical graph, requires RDKit")
    search.add_argument("--formula", help="molecular formula such as C8H10")
    search.add_argument("name", nargs="?", help="compound name such as caffeine or xylene")
    search.add_argument("--page", type=int, default=1)
    search.add_argument("--page-size", type=int, default=10)
    search.add_argument(
        "--details", action="store_true", help="include SMILES and record links"
    )
    search.add_argument(
        "--exact", action="store_true", help="Limit to complete names or synonyms"
    )
    search.add_argument(
        "--html", type=Path, help="Save an offline page with optional RDKit drawings"
    )
    search.add_argument("--offline", action="store_true")
    search.add_argument("--cache-dir", type=Path)
    check = commands.add_parser(
        "check",
        help="execute a trusted Python setup and check its experiment or simulation",
    )
    check.add_argument(
        "path", type=Path, help="trusted Python file (top-level code will execute)"
    )
    given = sys.argv[1:]
    rest: list[str] = []
    if given[:1] == ["tool"] and "--" in given:
        cut = given.index("--")
        given, rest = given[:cut], given[cut + 1 :]
    args = parser.parse_args(given)
    if args.command == "studio":
        from .studio._server import serve

        try:
            return serve(
                args.output, args.cache_dir, args.offline, args.port, browser=args.open
            )
        except (OSError, ValueError, RuntimeError) as exc:
            print(f"Studio could not start. {exc}", file=sys.stderr)
            return 2
    if args.command == "doctor":
        from ._discovery import inventory, probe

        found = probe() if args.test else inventory()
        print(found)
        return int(args.test and any(x in found for x in (" BROKEN ", " WRONG ")))
    if args.command == "prepare":
        return _prepare(args)
    if args.command == "words":
        return _words(args)
    if args.command == "api":
        return _api()
    if args.command == "tools":
        try:
            return _tools(args)
        except BrokenPipeError:
            # The reader, such as head, has seen enough.
            os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
            return 0
    if args.command == "tool":
        return _tool(args, rest)
    if args.command in ("new", "run", "translate", "job"):
        return _study(args)
    if args.command == "search":
        from .bio import BioError, Ligand

        try:
            page = Ligand.search(
                args.name,
                formula=args.formula,
                smiles=args.smiles,
                page=args.page,
                exact=args.exact,
                page_size=args.page_size,
                offline=args.offline,
                cache_dir=args.cache_dir,
            )
            if args.html:
                print("Saved", page.save_html(args.html))
        except (BioError, OSError) as exc:
            print(f"Search failed. {exc}", file=sys.stderr)
            return 2
        print(page.describe(details=args.details))
        return 0
    path: Path = args.path
    if not path.is_file() or path.suffix != ".py":
        parser.error("Provide a trusted .py file that exists.")
    try:
        namespace = runpy.run_path(str(path))
        subject = namespace.get("experiment", namespace.get("simulation"))
        if not isinstance(subject, (Simulation, Experiment)):
            raise ValueError(
                "Define a module-level 'simulation' or 'experiment' using Kidepolku."
            )
        report = subject.check()
    except Exception as exc:
        print(f"Could not check {path.name}: {exc}", file=sys.stderr)
        return 2
    print(report)
    return 0 if report.ok else 1
