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
    check = commands.add_parser(
        "check",
        help="execute a trusted Python setup and check its experiment or simulation",
    )
    check.add_argument(
        "path", type=Path, help="trusted Python file (top-level code will execute)"
    )
    args = parser.parse_args()
    if args.command == "doctor":
        from ._discovery import inventory

        print(inventory())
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
