"""Time a fixed P10 workload on one allocation. Never submit or start production."""

import argparse
import hashlib
import json
import math
import os
import re
import sys
import time
from pathlib import Path

from kidepolku import LAMMPS, NeonLiquid, g_per_cm3, kJ_per_mol
from kidepolku.lammps.ne3 import verified_root
from kidepolku.neon_pressure import _minimum

RANKS = (1, 8, 32, 64)
STEPS = 2000
BUDGET = 20_000
MARGIN = 1.25
MODELS = ("M1", "M3")


def loop_seconds(log: str, ranks: int, steps: int) -> float:
    """Reject missing timers, singleton launches, incorrect work and unsafe builds."""
    loops = re.findall(
        r"^Loop time of (\S+) on (\d+) procs for (\d+) steps with (\d+) atoms\s*$",
        log,
        re.M,
    )
    grids = re.findall(r"^\s*(\d+) by (\d+) by (\d+) MPI processor grid\s*$", log, re.M)
    if len(grids) != 1 or math.prod(map(int, grids[0])) != ranks:
        raise ValueError(f"Expected one MPI grid with {ranks} ranks. Check srun and MPI.")
    if len(loops) != 1 or tuple(map(int, loops[0][1:])) != (ranks, steps, 4000):
        raise ValueError("Unexpected LAMMPS loop, ranks, steps or atoms.")
    seconds = float(loops[0][0])
    if not math.isfinite(seconds) or seconds <= 0:
        raise ValueError("Invalid LAMMPS loop time.")
    if re.findall(r"^Dangerous builds\s*=\s*(\d+)", log, re.M) != ["0"]:
        raise ValueError("Require one safe neighbor-build report.")
    return seconds


def run_case(root: Path, label: str, ranks: int, executable: str, plugin: Path) -> None:
    """Run the standard guarded workflow with a separate one-step plugin check."""
    probe = label == "probe"
    steps = 1 if probe else STEPS
    folder = root / label
    start = time.monotonic()
    state = NeonLiquid(
        1.20894944082 * g_per_cm3, seed=941038, atoms=4000, three_body=label != "M1"
    )
    stride = 1 if probe else 100
    backend = LAMMPS(
        executable=executable,
        directory=folder,
        neon_plugin=plugin,
        thermo_every=stride,
        dump_every=steps,
        velocities=True,
        monitor_minimum=True,
    )
    run = state.simulation().sample_stress(every=stride).run(steps, backend)
    elapsed = time.monotonic() - start
    seconds = loop_seconds((folder / "log.lammps").read_text(), ranks, steps)
    minimum = _minimum(folder / "minimum.dat", steps)
    initial = run.stress[0]
    # Fixed disordered start, one-rank reference in docs/NEON_PRESSURE.md.
    if label != "M1" and (
        initial.three_body is None
        or not math.isclose(initial.three_body.pressure.value, 10.0900553092, abs_tol=1e-6)
    ):
        raise ValueError(
            "Missing or unexpected direct Ne3 pressure for the fixed P10 start."
        )
    report = dict(
        case=label,
        ranks=ranks,
        steps=steps,
        version=run.engine_version,
        elapsed_s=elapsed,
        loop_s=seconds,
        minimum_A=minimum,
        initial_pressure_MPa=initial.pressure.value,
        initial_pe_kJ_mol=run.thermo[0].potential_energy.to(kJ_per_mol).value,
        files=run.hashes,
    )
    (folder / "timing.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    print(f"PASS {label} ranks={ranks} loop_s={seconds:g} wall_s={elapsed:.3f}", flush=True)


def benchmark(root: Path, ranks: int, executable: str, probe_only: bool) -> None:
    """Require the probe on this allocation to succeed before either timed run."""
    root.mkdir(parents=True, exist_ok=False)
    label = "probe"
    try:
        plugin = verified_root(os.environ.get("KIDEPOLKU_NEON_PLUGIN"))
        for label in ("probe",) if probe_only else ("probe", *MODELS):
            print(f"Starting {label} on {ranks} MPI ranks", flush=True)
            run_case(root, label, ranks, executable, plugin)
    except (OSError, ValueError, RuntimeError) as exc:
        message = (
            f"STOP at {label} on {ranks} ranks. No further runs. "
            f"Check MPI, Ne3 plugin ABI, hashes and {label}/screen.txt. {exc}"
        )
        (root / "FAILED.txt").write_text(message + "\n")
        raise RuntimeError(message) from exc
    if not probe_only:
        (root / "complete").write_text(f"{ranks}\n")


def project(ranks: int, timings: list[tuple[float, float]]) -> tuple[float, float]:
    """Return padded campaign core-hours and longest predicted replica hours."""
    if ranks not in RANKS or len(timings) != 2:
        raise ValueError("Need one M1 and one M3 timing at an allowed rank count.")
    hours = []
    for loop, wall in timings:
        if not (0 < loop <= wall and math.isfinite(wall)):
            raise ValueError("Invalid elapsed or loop time.")
        hours.append(MARGIN * (wall + 99 * loop) / 3600)
    return 20 * ranks * sum(hours), max(hours)


def summarize(roots: list[Path]) -> None:
    """Compare completed jobs from the same input and engine against one MPI rank."""
    jobs: dict[int, list[tuple[float, float]]] = {}
    identities: dict[str, tuple[str, str, str]] = {}
    starts: dict[str, tuple[float, float]] = {}
    for root in roots:
        ranks = int((root / "complete").read_text())
        if ranks not in RANKS or ranks in jobs or (root / "FAILED.txt").exists():
            raise ValueError("Need a unique successful job per rank count.")
        jobs[ranks] = []
        for label in ("probe", *MODELS):
            folder = root / label
            row = json.loads((folder / "timing.json").read_text())
            steps = 1 if label == "probe" else STEPS
            if (row["case"], row["ranks"], row["steps"]) != (label, ranks, steps):
                raise ValueError("Unexpected benchmark case.")
            hashes = row["files"]
            for name in ("in.lammps", "system.data", "log.lammps"):
                with (folder / name).open("rb") as stream:
                    if hashlib.file_digest(stream, "sha256").hexdigest() != hashes[name]:
                        raise ValueError(f"Changed file {folder / name}")
            identity = (row["version"], hashes["in.lammps"], hashes["system.data"])
            if identities.setdefault(label, identity) != identity:
                raise ValueError("Engine version or initial inputs differ across jobs.")
            initial = (row["initial_pressure_MPa"], row["initial_pe_kJ_mol"])
            base = starts.setdefault("M1" if label == "M1" else "M3", initial)
            if not all(
                math.isclose(a, b, abs_tol=1e-7, rel_tol=1e-9)
                for a, b in zip(initial, base, strict=True)
            ):
                raise ValueError("Initial pressure or energy differs across MPI runs.")
            loop = loop_seconds((folder / "log.lammps").read_text(), ranks, steps)
            if loop != row["loop_s"]:
                raise ValueError("Inconsistent timing.")
            if label != "probe":
                jobs[ranks].append((loop, row["elapsed_s"]))
    if 1 not in jobs:
        raise ValueError("Include a completed one-rank baseline to measure speedup.")
    print("ranks M1_speedup M3_speedup core_hours longest_hours budget_screen")
    for ranks, pair in sorted(jobs.items()):
        cost, longest = project(ranks, pair)
        speed = [
            baseline[0] / test[0] for baseline, test in zip(jobs[1], pair, strict=True)
        ]
        feasible = ranks > 1 and speed[1] > 1 and cost <= BUDGET and longest < 24
        print(
            ranks,
            *(f"{v:.3f}" for v in speed),
            f"{cost:.1f}",
            f"{longest:.2f}",
            "REVIEW" if feasible else "HOLD",
        )


def main() -> None:
    """Run one benchmark or summarize existing output directories offline."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summarize", nargs="+", type=Path)
    parser.add_argument("--ranks", type=int, choices=RANKS)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--executable")
    parser.add_argument("--probe-only", action="store_true")
    args = parser.parse_args()
    if args.summarize:
        summarize(args.summarize)
    elif args.ranks and args.output and args.executable:
        benchmark(args.output, args.ranks, args.executable, args.probe_only)
    else:
        parser.error("Provide --summarize or --ranks, --output and --executable.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, RuntimeError) as error:
        sys.exit(str(error))
