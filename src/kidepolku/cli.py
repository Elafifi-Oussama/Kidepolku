"""Inspect local providers or check trusted Python setup files."""

import argparse
import runpy
import sys
from pathlib import Path

from . import Experiment, Simulation, __version__


def main() -> int:
    """Check a trusted script defining experiment or simulation and return a status."""
    parser = argparse.ArgumentParser(prog="kidepolku")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("doctor", help="list local providers without starting any engines")
    studio = commands.add_parser("studio", help="open the local 3D research workspace")
    studio.add_argument("--offline", action="store_true", help="never contact PubChem")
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
            return serve(args.output, args.cache_dir, args.offline, args.port)
        except (OSError, ValueError, RuntimeError) as exc:
            print(f"Studio could not start. {exc}", file=sys.stderr)
            return 2
    if args.command == "doctor":
        from ._discovery import inventory

        print(inventory())
        return 0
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
