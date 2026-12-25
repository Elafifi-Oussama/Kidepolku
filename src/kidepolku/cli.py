"""Inspect local providers or check trusted Python setup files."""

import argparse
import io
import os
import runpy
import sys
from difflib import get_close_matches
from pathlib import Path

from . import Experiment, Simulation, Study, __version__
from .study import KINDS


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
            return 0 if report.ok else 1
        run = study.run(output=args.output)
        print(run)
        print(f"Saved in {run.directory}")
        return 1 if run.failures else 0
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"Study stopped. {exc}", file=sys.stderr)
        return 2
    return 0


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
    args = parser.parse_args()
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
    if args.command == "words":
        return _words(args)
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
