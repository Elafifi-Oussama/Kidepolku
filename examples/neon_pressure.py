"""One independent NVT neon measurement per invocation. No implicit submission."""

import argparse
import hashlib
import json
import math
import os
import statistics
from pathlib import Path

from kidepolku import LAMMPS, NeonLiquid, fs, g_per_cm3, ps
from kidepolku.lammps import stress
from kidepolku.neon_pressure import _minimum

# Campaign density and seed indices from docs/NEON_BENCHMARK_AUDIT.md.
STATES = {
    "P05": (1.18072682895, 0),
    "P10": (1.20894944082, 1),
    "P15.654": (1.235686235784, 3),
    "P25": (1.27228230127, 2),
}


def state_for(task: int, *, pilot: bool = False) -> tuple[str, NeonLiquid]:
    """Map array tasks to independent state, model and replica seeds."""
    if not 0 <= task < 40:
        raise ValueError("Choose a task in 0..39.")
    name = tuple(STATES)[task // 10]
    density, index = STATES[name]
    model = (task // 5) % 2
    replica = task % 5 + 1
    if pilot and model:
        raise ValueError("The 1100-site pilot box is too small for M3.")
    seed = 930001 + 10000 * index + 1000 * model + 37 * replica
    state = NeonLiquid(
        density * g_per_cm3,
        seed=seed,
        atoms=1100 if pilot else 4000,
        three_body=bool(model),
    )
    return f"{name}-M{3 if model else 1}-r{replica}", state


# Article Tables 5 and 8 rounded as in docs/NEON_BENCHMARK_AUDIT.md.
# Each row contains reference MPa and M1 and M3 (mean, replica SEM) in MPa.
ARTICLE = {
    "P05": (5.0, (-0.617, 0.063), (5.819, 0.086)),
    "P10": (10.0, (3.702, 0.028), (10.900, 0.055)),
    "P15.654": (15.6539853312, (8.694, 0.011), (16.586, 0.096)),
    "P25": (25.0, (17.003, 0.043), (25.875, 0.041)),
}


def _replica(directory: Path, state: NeonLiquid) -> float:
    record = json.loads((directory / "pressure.json").read_text())
    expected = dict(
        atoms=4000,
        model="M3" if state.three_body else "M1",
        position_and_velocity_seed=state.seed,
        first_step=100000,
        last_step=200000,
        stride_fs=50,
        samples=1001,
        dangerous_builds=0,
    )
    if (
        any(record.get(k) != v for k, v in expected.items())
        or not math.isclose(
            record["density_g_cm3"], state.density.to(g_per_cm3).value, rel_tol=1e-10
        )
        or not (1.21 <= record["minimum_angstrom"] < 15)
    ):
        raise ValueError(f"{directory.name} is not a complete full-size replica.")
    for name in ("stress.dat", "minimum.dat", "in.lammps", "system.data"):
        with (directory / name).open("rb") as stream:
            if (
                hashlib.file_digest(stream, "sha256").hexdigest()
                != record["files_sha256"][name]
            ):
                raise ValueError(f"Hash mismatch in {directory.name}/{name}")
    if _minimum(directory / "minimum.dat", 200000) != record["minimum_angstrom"]:
        raise ValueError("Replica minimum disagrees with distance series.")
    samples = stress.read(
        directory / "stress.dat",
        three_body=state.three_body,
        every=100,
        steps=200000,
        timestep=0.5 * fs,
        thermo=(),
    )
    mean = statistics.fmean(r.total.pressure.value for r in samples if r.step >= 100000)
    if not math.isclose(mean, record["pressure_MPa"], rel_tol=0, abs_tol=1e-10):
        raise ValueError("Replica mean disagrees with tensor series.")
    return mean


def article_check(m1: bool, m3: bool) -> str:
    """Numerical candidates only. A verdict requires a comparable equilibrated study."""
    if m1 and m3:
        return "1 Reproduced (both within combined SE)"
    if m1 or m3:
        return "2 Partially reproduced (" + ("M1 only)" if m1 else "M3 only)")
    return "4 Discrepancy found (both outside combined SE)"


def summarize(output: Path) -> dict[str, str]:
    """Require all 40 NVT measurements before computing across-replica statistics."""
    replicas = []
    for task in range(40):
        label, state = state_for(task)
        replicas.append(_replica(output / label, state))
    print("state model mean_MPa replica_SEM delta_article_MPa combined_SE")
    matches: dict[str, list[bool]] = {name: [] for name in STATES}
    for model in (0, 1):
        squared = []
        for i, name in enumerate(STATES):
            start = 10 * i + 5 * model
            five = replicas[start : start + 5]
            mean = statistics.fmean(five)
            sem = statistics.stdev(five) / math.sqrt(5)
            reference, m1, m3 = ARTICLE[name]
            expected, error = (m1, m3)[model]
            matches[name].append(abs(mean - expected) <= math.hypot(sem, error))
            squared.append((mean - reference) ** 2)
            print(
                name,
                ("M1", "M3")[model],
                mean,
                sem,
                mean - expected,
                math.hypot(sem, error),
            )
        print(
            ("M1", "M3")[model],
            "RMSE vs reference (MPa)",
            math.sqrt(statistics.fmean(squared)),
        )
    return {name: article_check(pair[0], pair[1]) for name, pair in matches.items()}


def check_models(output: Path, executable: str) -> None:
    """A P10 dynamics check at matched starts. Two frames cannot estimate SE."""
    for m3 in (False, True):
        state = NeonLiquid(
            1.20894944082 * g_per_cm3, seed=941038, atoms=2400, three_body=m3
        )
        engine = LAMMPS(
            executable=executable,
            neon_plugin=os.getenv("KIDEPOLKU_NEON_PLUGIN"),
            directory=output / ("shortM3" if m3 else "shortM1"),
            monitor_minimum=True,
            thermo_every=10,
            dump_every=100,
            velocities=True,
        )
        run = state.simulation().run(100, engine)
        print(
            engine.directory,
            "minimum",
            _minimum(run.directory / "minimum.dat", 100),
            "angstrom",
        )
        for row in run.stress:
            print(row.time, row.temperature, row.pressure)


def main() -> None:
    """Run a short M1 pilot by default. Require an explicit array task for a full run."""
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--full-task", type=int, choices=range(40))
    mode.add_argument("--pilot", choices=STATES, default="P10")
    mode.add_argument("--summarize", action="store_true")
    mode.add_argument("--check-models", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--executable", default="lmp")
    args = parser.parse_args()
    if args.summarize:
        candidates = summarize(args.output)
        print("Article Check candidates only. Verify equilibration and independence first.")
        for state_name, candidate in candidates.items():
            print(state_name, candidate)
        return
    if args.check_models:
        check_models(args.output, args.executable)
        return
    pilot = args.full_task is None
    task = 10 * tuple(STATES).index(args.pilot) if pilot else args.full_task
    label, state = state_for(task, pilot=pilot)
    directory = args.output / label
    backend = LAMMPS(
        executable=args.executable,
        directory=directory,
        neon_plugin=os.getenv("KIDEPOLKU_NEON_PLUGIN"),
    )
    print(label, state, state.side, flush=True)
    result = state.measure_pressure(
        backend=backend,
        equilibration=(1 if pilot else 50) * ps,
        window=(2.5 if pilot else 50) * ps,
        block_samples=10 if pilot else 100,
    )
    print("Pressure", result.pressure, "block SE", result.standard_error)
    print(
        "Temperature",
        result.temperature,
        "density",
        result.density,
        "minimum",
        result.minimum_distance,
    )
    print(result.run.directory)


if __name__ == "__main__":
    main()
