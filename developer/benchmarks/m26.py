"""M26. Measure short-time NVE energy errors in a shared 216-site Ar cell."""

import argparse
import csv
import hashlib
import json
import math
import platform
import shutil
import subprocess
import sys
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from importlib import import_module
from pathlib import Path
from typing import Any

import kidepolku as kp
from kidepolku._portable import State, initial_state
from kidepolku.lammps.parse import Thermo

ROOT = Path(__file__).resolve().parents[2]
TIMESTEPS_FS = (2.0, 1.0, 0.5)
DURATION_FS = 1000
SAMPLE_FS = 2
INPUTS = {
    "LAMMPS": ("in.lammps", "system.data"),
    "OpenMM": ("system.xml", "integrator.xml", "initial.xml"),
    "GROMACS": ("system.gro", "system.top", "run.mdp"),
}
INITIAL_ATOL = 0.02
CLOSURE_ATOL = 0.001
PEAK_FRACTION = 0.001
KINETIC = 0.5 * (3 * 216 - 3) * 0.00831446261815324 * 85
Vectors = Sequence[Sequence[float]]


class _Unavailable(RuntimeError):
    """A prerequisite for the comparison is missing."""


def _sha(path: Path) -> str:
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def _revision() -> str:
    git = ["git", "-C", str(ROOT)]
    package = Path(kp.__file__).resolve().parent
    if package != ROOT / "src/kidepolku" or subprocess.check_output(
        [*git, "status", "--porcelain", "--", "src/kidepolku", "pyproject.toml"]
    ):
        raise _Unavailable(
            "Use a clean editable Kidepolku installation from this checkout."
        )
    return subprocess.check_output([*git, "rev-parse", "HEAD"], text=True).strip()


def _providers() -> dict[str, str]:
    for exe in ("lmp", "gmx"):
        if not shutil.which(exe):
            raise _Unavailable(f"Missing local executable on PATH: {exe}")
    mm = import_module("openmm")
    reader = import_module("MDAnalysis")
    if not ((8, 6) <= tuple(map(int, mm.__version__.split(".")[:2])) < (9, 0)):
        raise _Unavailable("Use OpenMM >=8.6,<9.")
    if "Reference" not in {
        mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())
    }:
        raise _Unavailable("Missing the OpenMM Reference platform.")
    if reader.__version__ != "2.11.0":
        raise _Unavailable("Use MDAnalysis==2.11.0 for the TRR reader.")
    return {"MDAnalysis": reader.__version__, "OpenMM": mm.__version__}


def argon(dt_fs: float) -> kp.Simulation:
    """Set up the same simple cubic lattice and shared velocities for each step size."""
    if dt_fs not in TIMESTEPS_FS:
        raise ValueError("Choose 2, 1 or 0.5 fs.")
    atom = kp.Atom("Ar", mass=39.948 * kp.g_per_mol, charge=0 * kp.e)
    return kp.Simulation(
        system=kp.System.from_atoms([atom] * 216, kp.Box.cubic(2.2 * kp.nm)).on_grid(
            (6, 6, 6)
        ),
        ensemble=kp.NVE(initial_temperature=85 * kp.K, shared_velocities=True),
        timestep=dt_fs * kp.fs,
        seed=42,
        potential=kp.LennardJones.for_substance("argon"),
    )


def lattice_energy() -> float:
    """Sum the five occupied neighbour shells once per pair, in kJ/mol of cells."""

    def pair(r: float) -> float:
        return 4 * 0.996 * ((0.3405 / r) ** 12 - (0.3405 / r) ** 6)

    shift = pair(2.5 * 0.3405)
    return 108 * math.fsum(
        count * (pair(2.2 * math.sqrt(s) / 6) - shift)
        for s, count in enumerate((6, 12, 8, 6, 24), 1)
    )


@dataclass(frozen=True)
class Metrics:
    """Cell errors on the full integration grid and the common 2 fs clock."""

    initial_kJ_mol: float
    final_kJ_mol: float
    net_kJ_mol: float
    peak_abs_kJ_mol: float
    peak_time_fs: float
    peak_fraction_K0: float
    rms_kJ_mol: float
    slope_kJ_mol_ps: float


def metrics(energies: Sequence[float], dt_fs: float) -> Metrics:
    """Check all steps for excursions and compare fluctuations at identical times."""
    if dt_fs not in TIMESTEPS_FS or (len(energies) - 1) * dt_fs != DURATION_FS:
        raise ValueError("Expected 1 ps including both endpoints on an approved clock.")
    if not all(map(math.isfinite, energies)):
        raise ValueError("Nonfinite energy.")
    delta = [e - energies[0] for e in energies]
    peak = max(range(len(delta)), key=lambda i: abs(delta[i]))
    common = delta[:: int(SAMPLE_FS / dt_fs)]
    mean = math.fsum(common) / len(common)
    centered = [e - mean for e in common]
    times = [(i * SAMPLE_FS - DURATION_FS / 2) / 1000 for i in range(len(common))]
    slope = math.fsum(t * e for t, e in zip(times, centered, strict=True)) / math.fsum(
        t * t for t in times
    )
    return Metrics(
        energies[0],
        energies[-1],
        delta[-1],
        abs(delta[peak]),
        peak * dt_fs,
        abs(delta[peak]) / KINETIC,
        math.sqrt(math.fsum(e * e for e in centered) / len(common)),
        slope,
    )


def validate_rows(rows: Sequence[Thermo], steps: int) -> list[tuple[float, float, float]]:
    """Read synchronized U, K and total E with units and an independent initial check."""
    if len(rows) != steps + 1:
        raise ValueError("Incomplete thermo series.")
    values = []
    for i, row in enumerate(rows):
        if row.step != i:
            raise ValueError(f"Unexpected step at sample {i}.")
        u, k, e = (
            q.to(kp.kJ_per_mol).value
            for q in (row.potential_energy, row.kinetic_energy, row.total_energy)
        )
        if not all(map(math.isfinite, (u, k, e))) or k < 0 or abs(u + k - e) > CLOSURE_ATOL:
            raise ValueError(f"Invalid energy components at step {i}.")
        if i == 0 and (
            abs(u - lattice_energy()) > INITIAL_ATOL or abs(k - KINETIC) > INITIAL_ATOL
        ):
            raise ValueError("Incorrect initial lattice or kinetic energy.")
        values.append((u, k, e))
    return values


def _max_error(observed: Vectors, target: Vectors, tol: float) -> float:
    if len(target) != 216 or any(len(row) != 3 for row in target):
        raise ValueError("Expected 216 Ar sites.")
    errors = [
        abs(a - b)
        for x, y in zip(observed, target, strict=True)
        for a, b in zip(x, y, strict=True)
    ]
    if not all(map(math.isfinite, errors)) or max(errors) > tol:
        raise ValueError("Initial state mismatch in ordered positions or velocities.")
    return max(errors)


def _require(path: Path, lines: set[str]) -> None:
    if missing := lines.difference(path.read_text().splitlines()):
        raise ValueError(f"Missing controls in {path.name}: {sorted(missing)}")


def _run(
    sim: kp.Simulation, state: State, name: str, folder: Path
) -> tuple[tuple[Thermo, ...], dict[str, float]]:
    """Read each native step-zero state independently of the shared state generator."""
    n = state.steps
    positions: Vectors
    velocities: Vectors
    if name == "LAMMPS":
        run = sim.run(
            n,
            kp.LAMMPS(
                directory=folder,
                thermo_every=1,
                dump_every=n,
                velocities=True,
                block_size=10,
            ),
        )
        rows = run.thermo
        frame = run.trajectory[0]
        if (
            frame.step != 0
            or frame.velocities is None
            or [(lo.to(kp.nm).value, hi.to(kp.nm).value) for lo, hi in frame.bounds]
            != [(0, 2.2)] * 3
        ):
            raise ValueError("Missing step-zero LAMMPS velocities or wrong cell.")
        positions = [[q.to(kp.nm).value for q in v] for v in frame.positions]
        velocities = [[q.to(kp.nm / kp.ps).value for q in v] for v in frame.velocities]
        _require(
            folder / "in.lammps",
            {
                "units real",
                "boundary p p p",
                "pair_style lj/cut 8.5125",
                "pair_modify shift yes tail no",
                "fix integrate all nve",
                f"timestep {state.dt * 1000:g}",
                "thermo 1",
                f"run {n}",
            },
        )
    elif name == "OpenMM":
        rows = sim.run(n, kp.OpenMM(directory=folder)).thermo
        mm = import_module("openmm")
        first = mm.XmlSerializer.deserialize((folder / "initial.xml").read_text())
        stepper = mm.XmlSerializer.deserialize((folder / "integrator.xml").read_text())
        unit = mm.unit
        if (
            first.getStepCount() != 0
            or first.getPeriodicBoxVectors(asNumpy=True)
            .value_in_unit(unit.nanometer)
            .tolist()
            != [[2.2, 0, 0], [0, 2.2, 0], [0, 0, 2.2]]
            or stepper.getStepSize().value_in_unit(unit.picosecond) != state.dt
            or [
                tuple(stepper.getComputationStep(i))
                for i in range(stepper.getNumComputations())
            ]
            != [
                (mm.CustomIntegrator.ComputePerDof, "v", "v+0.5*dt*f/m"),
                (mm.CustomIntegrator.ComputePerDof, "x", "x+dt*v"),
                (mm.CustomIntegrator.ComputePerDof, "v", "v+0.5*dt*f/m"),
            ]
        ):
            raise ValueError("OpenMM initial cell, step or velocity Verlet mismatch.")
        positions = first.getPositions(asNumpy=True).value_in_unit(unit.nanometer).tolist()
        velocities = (
            first.getVelocities(asNumpy=True)
            .value_in_unit(unit.nanometer / unit.picosecond)
            .tolist()
        )
    elif name == "GROMACS":
        rows = sim.run(n, kp.GROMACS(directory=folder)).thermo
        _require(
            folder / "run.mdp",
            {
                "integrator = md-vv",
                "gen-vel = no",
                "pbc = xyz",
                "rvdw = 0.85125",
                "vdw-modifier = Potential-shift",
                "DispCorr = no",
                "tcoupl = no",
                "pcoupl = no",
                f"nsteps = {n}",
                f"dt = {state.dt}",
                "nstenergy = 1",
            },
        )
        trr = import_module("MDAnalysis.coordinates.TRR")
        with trr.TRRReader(str(folder / "run.trr"), convert_units=False) as reader:
            first = reader[0]
            box = first.dimensions
            if (
                first.data["step"] != 0
                or first.time != 0
                or not first.has_velocities
                or box is None
                or any(
                    not math.isclose(x, y, abs_tol=1e-6, rel_tol=0.0)
                    for x, y in zip(box.tolist(), [2.2, 2.2, 2.2, 90, 90, 90], strict=True)
                )
            ):
                raise ValueError("GROMACS step-zero cell or velocity mismatch.")
            positions = first.positions.tolist()
            velocities = first.velocities.tolist()
    else:
        raise ValueError("Unknown M26 provider.")
    tol = 1e-6 if name == "GROMACS" else 1e-12
    return rows, {
        "max_position_error_nm": _max_error(positions, state.positions, tol),
        "max_velocity_error_nm_ps": _max_error(velocities, state.velocities, tol),
    }


def _evidence(folder: Path, name: str, state: State) -> dict[str, Any]:
    record = json.loads((folder / "provenance.json").read_bytes())
    lmp = name == "LAMMPS"
    if (
        (record["backend"]["name"] if lmp else record["engine"]) != name
        or record["mode"] != "local-execution"
        or record["inputs"]
        != json.loads(json.dumps(state.metadata["inputs"], allow_nan=False))
        or record["seed"] != 42
        or record["steps"] != state.steps
        or (record["backend"]["thermo_every"] if lmp else record["sample_every"]) != 1
        or (name == "OpenMM" and record["platform"] != "Reference")
    ):
        raise ValueError(f"{name} protocol mismatch in provenance.")
    hashes = record["files_sha256" if lmp else "sha256"]
    required = {
        "LAMMPS": ("log.lammps", "trajectory.dump"),
        "OpenMM": ("thermo.csv", "trajectory.dcd"),
        "GROMACS": ("thermo.csv", "run.trr", "energy.xvg"),
    }[name]
    if not set((*INPUTS[name], *required)).issubset(hashes):
        raise ValueError(f"{name} evidence incomplete.")
    for filename, digest in hashes.items():
        path = folder / filename
        if (
            Path(filename).name != filename
            or path.is_symlink()
            or not path.is_file()
            or _sha(path) != digest
        ):
            raise ValueError(f"{name} artifact mismatch for {filename}.")
    return {
        "version": record["engine_version" if lmp else "version"],
        "implementation": "LAMMPS real"
        if lmp
        else record["precision" if name == "GROMACS" else "platform"],
        "inputs_sha256": {k: hashes[k] for k in INPUTS[name]},
    }


def refinement(series: Sequence[Metrics]) -> dict[str, Any]:
    """Apply the peak and refinement screens and retain failed observations."""
    if len(series) != 3:
        raise ValueError("Require the three timesteps from coarse to fine.")
    rms = [x.rms_kJ_mol for x in series]
    if not all(math.isfinite(x) and x > 0 for x in rms):
        raise ValueError("Unresolved RMS fluctuation. Inspect the energy series.")
    ratios = [a / b for a, b in zip(rms[:-1], rms[1:], strict=True)]
    return {
        "rms_ratios": ratios,
        "apparent_orders": [math.log2(x) for x in ratios],
        "warnings": [
            f"RMS did not decrease from {TIMESTEPS_FS[i]:g} to {TIMESTEPS_FS[i + 1]:g} fs (ratio {ratio:.6g})."
            for i, ratio in enumerate(ratios)
            if ratio <= 1
        ],
        "peak_within_budget": all(x.peak_fraction_K0 <= PEAK_FRACTION for x in series),
        "finest_rms_below_coarsest": rms[-1] < rms[0],
    }


def _measure(folder: Path, record: dict[str, Any]) -> None:
    base = initial_state(argon(2), 500)
    inputs = base.metadata["inputs"]
    record["protocol"] = {
        "potential": inputs["potential"],
        "ensemble": inputs["ensemble"],
        "box_nm": base.box,
        "mass_g_mol": base.mass,
        "atom_count": len(base.positions),
        "seed": 42,
        "order": "6 x 6 x 6 simple cubic grid, z varies fastest",
        "velocity_unit": "nm/ps",
        "integrator": "velocity Verlet with synchronized velocities",
        "degrees_of_freedom": 645,
        "shared_state_sha256": hashlib.sha256(
            json.dumps([base.positions, base.velocities], allow_nan=False).encode()
        ).hexdigest(),
        "dt_fs": TIMESTEPS_FS,
        "duration_fs": DURATION_FS,
        "common_grid_fs": SAMPLE_FS,
        "initial_U_kJ_mol": lattice_energy(),
        "initial_K_kJ_mol": KINETIC,
    }
    table = []
    summaries: dict[str, Any] = {}
    record["engines"] = summaries
    with (folder / "energies.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            (
                "engine",
                "dt_fs",
                "step",
                "time_fs",
                "U_kJ_mol",
                "K_kJ_mol",
                "E_kJ_mol",
                "delta_E_kJ_mol",
            )
        )
        for name in INPUTS:
            runs = []
            series = []
            for dt in TIMESTEPS_FS:
                steps = int(DURATION_FS / dt)
                sim = argon(dt)
                state = initial_state(sim, steps)
                if (
                    state.metadata["seed"] != 42
                    or state.metadata["inputs"]["ensemble"]["name"] != "NVE"
                    or state.metadata["inputs"]["potential"]["shift"] is not True
                    or state.metadata["inputs"]["potential"]["tail"] is not False
                    or state.positions != base.positions
                    or state.velocities != base.velocities
                    or state.dt != dt / 1000
                    or state.mass != 39.948
                    or state.box != (2.2,) * 3
                    or (state.epsilon, state.sigma, state.cutoff)
                    != (0.996, 0.3405, 2.5 * 0.3405)
                ):
                    raise ValueError("Shared state, timestep or argon preset changed.")
                subdir = folder / f"{name}-{dt:g}fs"
                rows, errors = _run(sim, state, name, subdir)
                evidence = _evidence(subdir, name, state)
                values = validate_rows(rows, steps)
                for i, (u, k, e) in enumerate(values):
                    writer.writerow((name, dt, i, i * dt, u, k, e, e - values[0][2]))
                result = metrics([v[2] for v in values], dt)
                series.append(result)
                summary = {"engine": name, "dt_fs": dt, "steps": steps, **asdict(result)}
                table.append(summary)
                runs.append(
                    {
                        **summary,
                        **evidence,
                        **errors,
                        "directory": subdir.name,
                        "initial_U_kJ_mol": values[0][0],
                        "initial_K_kJ_mol": values[0][1],
                    }
                )
            summaries[name] = {"runs": runs, **refinement(series)}
    with (folder / "summary.csv").open("x", newline="") as stream:
        csv_out = csv.DictWriter(stream, fieldnames=list(table[0]))
        csv_out.writeheader()
        csv_out.writerows(table)
    record["csv_sha256"] = {f: _sha(folder / f) for f in ("summary.csv", "energies.csv")}
    failed = [
        name
        for name, result in summaries.items()
        if not (result["peak_within_budget"] and result["finest_rms_below_coarsest"])
    ]
    if failed:
        raise ValueError(f"Peak or refinement screen failed for {', '.join(failed)}.")


def report(folder: Path) -> dict[str, Any]:
    """Collect all nine native runs and classify missing or conflicting evidence."""
    record: dict[str, Any] = {
        "schema": "kidepolku.benchmark.m26.v1",
        "scope": "216 Ar sites, 1 ps NVE. No equilibrium or long-term stability claim.",
        "runner_sha256": _sha(Path(__file__)),
        "python": platform.python_version(),
        "kidepolku": kp.__version__,
        "system": platform.system(),
        "architecture": platform.machine(),
        "bounds": {
            "initial_U_or_K_kJ_mol": INITIAL_ATOL,
            "energy_closure_kJ_mol": CLOSURE_ATOL,
            "peak_fraction_K0": PEAK_FRACTION,
            "refinement": "RMS(0.5 fs) < RMS(2 fs)",
        },
        "sampling": "All steps for peak and signed net change. Every 2 fs from zero for population RMS about mean and OLS slope.",
        "units": "Per mole of cells. LAMMPS real kcal/mol x 4.184. OpenMM and GROMACS kJ/mol.",
    }
    try:
        record["revision"] = _revision()
        record["providers"] = _providers()
        _measure(folder, record)
        if record["revision"] != _revision():
            raise ValueError("Revision changed during comparison.")
        record["status"] = "PASS"
    except (_Unavailable, ImportError) as exc:
        record.update(status="UNVERIFIED", reason=str(exc))
    except (
        ValueError,
        RuntimeError,
        ArithmeticError,
        KeyError,
        OSError,
        subprocess.CalledProcessError,
    ) as exc:
        record.update(status="FAIL", reason=str(exc))
    return record


def main(argv: list[str] | None = None) -> int:
    """Save an inspectable NVE comparison without overwriting earlier runs."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="New local evidence directory")
    folder: Path = parser.parse_args(argv).directory
    output = folder / "report.json"
    try:
        folder.mkdir()
        data = report(folder)
        with output.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(data, f, sort_keys=True, allow_nan=False, indent=2)
            f.write("\n")
    except OSError as exc:
        print(f"Choose a new writable directory. {exc}", file=sys.stderr)
        return 2
    print(f"M26 {data['status']}  {output}  SHA-256 {_sha(output)}")
    if data["status"] != "PASS":
        print(data["reason"], file=sys.stderr)
        return 2 if data["status"] == "UNVERIFIED" else 1
    print("Engine     dt (fs)    Net change     Peak |dE|      RMS        Slope / ps")
    for name, evidence in data["engines"].items():
        for r in evidence["runs"]:
            print(
                f"{name:10} {r['dt_fs']:5g} {r['net_kJ_mol']:14.8f} {r['peak_abs_kJ_mol']:13.8f}"
                f" {r['rms_kJ_mol']:12.8f} {r['slope_kJ_mol_ps']:13.8f}"
            )
        for warning in evidence["warnings"]:
            print(f"Warning ({name}) {warning}")
    print("Energies in kJ/mol of cells. Short numerical check only.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
