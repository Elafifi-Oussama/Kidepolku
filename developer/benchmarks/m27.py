"""M27. Screen the kinetic marginal of argon under three local heat baths."""

import argparse
import csv
import json
import math
import platform
import shutil
import statistics
import subprocess
import sys
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from importlib import import_module
from pathlib import Path
from typing import Any

import m26

import kidepolku as kp
from kidepolku._portable import initial_state
from kidepolku.lammps.parse import Thermo
from kidepolku.provenance import _inputs

ROUTES = {
    "LAMMPS": "Kidepolku fix nvt, Nose-Hoover",
    "GROMACS": "Kidepolku run_v_rescale, System",
    "OpenMM": "Developer-only native CPU LangevinMiddle, projected half-step velocities",
}
SEEDS = (42, 137, 271, 523, 997)
STEPS = 16_000
EVERY = 25
DT_FS = 2
SKIP = 4000 // EVERY + 1
CLOCK = range(0, STEPS + 1, EVERY)
R = 0.00831446261815324
DOF = 3 * 216 - 3
TARGET = 85.0
EXPECTED_SD = TARGET * math.sqrt(2 / DOF)
MEAN_LIMIT = 1.0
SD_LIMIT = 0.20
CDF_LIMIT = 0.10
TEMP_ATOL = 0.001


@dataclass(frozen=True)
class Sample:
    """One kinetic energy in kJ/mol of cells and optional native temperature in K."""

    step: int
    kinetic: float
    native: float | None = None

    @property
    def temperature(self) -> float:
        """Convert the kinetic energy of the 645 internal modes to kelvin."""
        return 2 * self.kinetic / (DOF * R)


def _cell(seed: int) -> kp.Simulation:
    sim = replace(m26.argon(DT_FS), seed=seed)
    state = initial_state(sim, STEPS)
    if (
        len(state.positions) != 216
        or state.box != (2.2,) * 3
        or state.dt != 0.002
        or state.mass != 39.948
        or (state.epsilon, state.sigma, state.cutoff) != (0.996, 0.3405, 2.5 * 0.3405)
        or state.metadata["inputs"]["potential"]["shift"] is not True
        or state.metadata["inputs"]["potential"]["tail"] is not False
        or any(
            atom.symbol != "Ar"
            or atom.charge != 0 * kp.e
            or atom.mass != 39.948 * kp.g_per_mol
            for atom in sim.system.atoms()
        )
    ):
        raise ValueError("M27 requires the frozen M26 argon cell and a 2 fs timestep.")
    return sim


def bath(seed: int) -> kp.Simulation:
    """Specify the same cell and explicit controls for the two Kidepolku NVT routes."""
    return replace(
        _cell(seed),
        ensemble=kp.NVT(TARGET * kp.K, kp.Thermostat(100 * kp.fs)),
    )


def _sample(row: Thermo) -> Sample:
    return Sample(
        row.step, row.kinetic_energy.to(kp.kJ_per_mol).value, row.temperature.to(kp.K).value
    )


def _verify_files(folder: Path, hashes: dict[str, str], required: Sequence[str]) -> None:
    if not set(required).issubset(hashes):
        raise ValueError("Incomplete artifact inventory.")
    for name, digest in hashes.items():
        path = folder / name
        if (
            Path(name).name != name
            or path.is_symlink()
            or not path.is_file()
            or m26._sha(path) != digest
        ):
            raise ValueError(f"Artifact mismatch for {name}.")


def _native(name: str, seed: int, folder: Path) -> tuple[list[Sample], dict[str, Any]]:
    sim = bath(seed)
    lmp = name == "LAMMPS"
    outputs: tuple[str, ...]
    if lmp:
        run = sim.run(
            STEPS,
            kp.LAMMPS(
                directory=folder,
                thermo_every=EVERY,
                dump_every=STEPS,
                equilibration_fraction=0.25,
                block_size=20,
            ),
        )
        rows = run.thermo
        deck = folder / "in.lammps"
        m26._require(
            deck,
            {
                "units real",
                "boundary p p p",
                "pair_style lj/cut 8.5125",
                "pair_modify shift yes tail no",
                f"timestep {DT_FS}",
                f"run {STEPS}",
                f"velocity all create 85 {seed} mom yes rot no dist gaussian",
                "fix integrate all nvt temp 85 85 100",
                f"thermo {EVERY}",
            },
        )
        if (
            sum(line.strip().startswith("fix ") for line in deck.read_text().splitlines())
            != 1
        ):
            raise ValueError("Require one LAMMPS integrator and heat bath.")
        outputs = ("log.lammps", "trajectory.dump")
    elif name == "GROMACS":
        gmx = kp.GROMACS(directory=folder).run_v_rescale(sim, STEPS, group="System")
        rows = gmx.thermo[::EVERY]
        m26._require(
            folder / "run.mdp",
            {
                "integrator = md-vv",
                "tcoupl = v-rescale",
                "tc-grps = System",
                "tau-t = 0.1",
                "ref-t = 85.0",
                "nsttcouple = 1",
                "pcoupl = no",
                "constraints = none",
                "rvdw = 0.85125",
                "vdw-modifier = Potential-shift",
                "DispCorr = no",
                f"nsteps = {STEPS}",
                "dt = 0.002",
                f"ld-seed = {seed}",
            },
        )
        outputs = ("mdout.mdp", "energy.xvg", "thermo.csv")
    else:
        raise ValueError("Unsupported Kidepolku NVT route.")
    record = json.loads((folder / "provenance.json").read_bytes())
    if (
        record["mode"] != "local-execution"
        or record["seed"] != seed
        or record["steps"] != STEPS
        or record["inputs"] != json.loads(json.dumps(_inputs(sim)))
        or (record["backend"]["name"] if lmp else record["engine"]) != name
        or (not lmp and record["degrees_of_freedom"] != DOF)
    ):
        raise ValueError("NVT provenance mismatch.")
    hashes = record["files_sha256" if lmp else "sha256"]
    _verify_files(folder, hashes, (*m26.INPUTS[name], *outputs))
    if (
        abs(rows[0].potential_energy.to(kp.kJ_per_mol).value - m26.lattice_energy())
        > m26.INITIAL_ATOL
    ):
        raise ValueError("Wrong initial argon potential energy.")
    return [_sample(row) for row in rows], {
        "version": record["engine_version" if lmp else "version"],
        "implementation": "real" if lmp else record["precision"],
        "inputs_sha256": {f: hashes[f] for f in m26.INPUTS[name]},
    }


def internal_kinetic(velocities: Sequence[Sequence[float]]) -> float:
    """Project out translation for identical masses, without changing the simulation."""
    if len(velocities) != 216 or any(len(v) != 3 for v in velocities):
        raise ValueError("Expected 216 Ar velocity vectors.")
    squares = []
    for axis in zip(*velocities, strict=True):
        if not all(map(math.isfinite, axis)):
            raise ValueError("Nonfinite velocity.")
        com = statistics.fmean(axis)
        squares.append(math.fsum((v - com) ** 2 for v in axis))
    return 0.5 * 39.948 * math.fsum(squares)


def _reference(seed: int, folder: Path) -> tuple[list[Sample], dict[str, Any]]:
    """Use only the initial XML of the Ar NVE adapter as input to a native CPU bath."""
    mm = import_module("openmm")
    u = mm.unit
    start = folder / "initialization"
    run = _cell(seed).run(1, kp.OpenMM(directory=start))
    record = json.loads((start / "provenance.json").read_bytes())
    _verify_files(start, record["sha256"], m26.INPUTS["OpenMM"])
    system = mm.XmlSerializer.deserialize((start / "system.xml").read_text())
    first = mm.XmlSerializer.deserialize((start / "initial.xml").read_text())
    if (
        system.getNumParticles() != 216
        or system.getNumConstraints() != 0
        or system.getNumForces() != 1
        or not isinstance(system.getForce(0), mm.CustomNonbondedForce)
        or first.getStepCount() != 0
        or record["seed"] != seed
        or record["platform"] != "Reference"
        or abs(
            run.thermo[0].potential_energy.to(kp.kJ_per_mol).value - m26.lattice_energy()
        )
        > m26.INITIAL_ATOL
    ):
        raise ValueError("Unexpected OpenMM starting system.")
    integrator = mm.LangevinMiddleIntegrator(
        TARGET * u.kelvin, 10 / u.picosecond, DT_FS * u.femtosecond
    )
    integrator.setRandomNumberSeed(seed + 10_000)
    settings = folder / "langevin.xml"
    settings.write_text(mm.XmlSerializer.serialize(integrator), encoding="utf-8")
    cpu = mm.Platform.getPlatformByName("CPU")
    context = mm.Context(
        system, integrator, cpu, {"Threads": "1", "DeterministicForces": "true"}
    )
    context.setPositions(first.getPositions())
    context.setVelocities(first.getVelocities())
    samples = []
    # Archive the actual staggered velocities, including the initialization.
    np = import_module("numpy")
    velocities = np.empty((len(CLOCK), 216, 3), dtype="<f8")
    for i, step in enumerate(CLOCK):
        if step:
            integrator.step(EVERY)
        state = context.getState(getVelocities=True)
        if (
            state.getStepCount() != step
            or abs(state.getTime().value_in_unit(u.picosecond) - step * 0.002) > 1e-9
        ):
            raise ValueError("OpenMM reporting clock mismatch.")
        v = state.getVelocities(asNumpy=True).value_in_unit(u.nanometer / u.picosecond)
        velocities[i] = v
        samples.append(Sample(step, internal_kinetic(v.tolist())))
    raw = folder / "velocities_nm_ps.npy"
    np.save(raw, velocities, allow_pickle=False)
    evidence = {
        "velocities_nm_ps_sha256": m26._sha(raw),
        "version": mm.__version__,
        "implementation": "CPU",
        "noise_seed": seed + 10_000,
        "inputs_sha256": {
            f: m26._sha(folder / f)
            for f in (
                "initialization/system.xml",
                "initialization/initial.xml",
                "langevin.xml",
            )
        },
    }
    (folder / "reference.json").write_text(json.dumps(evidence, indent=2), encoding="utf-8")
    return samples, evidence


def _window(values: list[float], unit: kp.Unit) -> dict[str, Any]:
    # The V05 diagnostic is run separately for each seed and each moment.
    d = kp.diagnose([x * unit for x in values], interval=EVERY * DT_FS * kp.fs)
    return {
        "g": d.g,
        "effective_samples": d.effective_sample_size,
        "first_half_effective_samples": d.first_half.effective_sample_size,
        "second_half_effective_samples": d.second_half.effective_sample_size,
        "first_half": d.first_half.mean.value,
        "second_half": d.second_half.mean.value,
        "combined_half_sem": d.difference_sem.value,
        "drift": d.drift,
        "corrected_sem": None if d.uncertainty is None else d.uncertainty.value,
        "warnings": list(d.warnings),
    }


def _values(rows: Sequence[Sample], native: bool) -> list[float]:
    if len(rows) != len(CLOCK):
        raise ValueError("Missing or extra sample.")
    for step, r in zip(CLOCK, rows, strict=True):
        if r.step != step or not math.isfinite(r.temperature) or r.temperature <= 0:
            raise ValueError(f"Bad clock or kinetic energy at step {step}.")
        if native != (r.native is not None) or (
            r.native is not None
            and not math.isclose(r.native, r.temperature, rel_tol=0, abs_tol=TEMP_ATOL)
        ):
            raise ValueError(f"Temperature or DOF mismatch at step {step}.")
    return [r.temperature for r in rows[SKIP:]]


def shape(values: Sequence[float]) -> dict[str, float]:
    """Compute population moments and two-sided distance to a fixed chi-square law."""
    if not values or not all(math.isfinite(x) and x > 0 for x in values):
        raise ValueError("Expected finite positive temperatures.")
    stats = import_module("scipy.stats")
    points = stats.chi2.cdf([DOF * t / TARGET for t in sorted(values)], DOF)
    n = len(values)
    distance = max(max((i + 1) / n - q, q - i / n) for i, q in enumerate(points.tolist()))
    return {
        "mean_K": statistics.fmean(values),
        "sd_K": statistics.pstdev(values),
        "cdf_distance": distance,
    }


def _screens(metrics: dict[str, float]) -> dict[str, bool]:
    return {
        "mean": abs(metrics["mean_K"] - TARGET) <= MEAN_LIMIT,
        "spread": abs(metrics["sd_K"] - EXPECTED_SD) <= SD_LIMIT * EXPECTED_SD,
        "shape": metrics["cdf_distance"] <= CDF_LIMIT,
    }


def analyse(name: str, traces: Mapping[int, Sequence[Sample]]) -> dict[str, Any]:
    """Retain every start and separate distribution checks from sampling warnings."""
    if name not in ROUTES or set(traces) != set(SEEDS):
        raise ValueError("Require one supported route and five distinct protocol seeds.")
    windows = [_values(traces[s], native=name != "OpenMM") for s in SEEDS]
    if len({tuple(w) for w in windows}) != len(windows):
        raise ValueError("Duplicate replica history.")
    runs = []
    issues: list[str] = []
    for seed, values in zip(SEEDS, windows, strict=True):
        temp = _window(values, kp.K)
        second = _window([(x - TARGET) ** 2 for x in values], kp.K**2)
        for label, check in (("T", temp), ("squared deviation", second)):
            issues.extend(f"Seed {seed}, {label}: {w}" for w in check["warnings"])
        runs.append(
            {
                "seed": seed,
                **shape(values),
                "temperature_K": temp,
                "squared_deviation_K2": second,
                "max_native_difference_K": max(
                    (
                        abs(x.temperature - x.native)
                        for x in traces[seed]
                        if x.native is not None
                    ),
                    default=None,
                ),
            }
        )
    # Equal-sized histograms give each start 1/5 of the empirical distribution.
    metrics = shape([x for w in windows for x in w])
    checks = _screens(metrics)
    means = [statistics.fmean(w) for w in windows]
    mean = statistics.fmean(means)
    sem = statistics.stdev(means) / math.sqrt(len(means))
    if sem == 0:
        issues.append("Unresolved between-seed variation.")
    margin = float(import_module("scipy.stats").t.ppf(0.975, len(means) - 1)) * sem
    return {
        **metrics,
        "mean_K": mean,
        "screens": checks,
        "status": "FAIL" if not all(checks.values()) else "REVIEW" if issues else "PASS",
        "replica_sem_K": sem,
        "interval_95_K": None if issues else [mean - margin, mean + margin],
        "warnings": issues,
        "replicas": runs,
    }


def _providers() -> dict[str, str]:
    missing = [exe for exe in ("lmp", "gmx") if not shutil.which(exe)]
    if missing:
        raise m26._Unavailable(f"Missing on PATH: {', '.join(missing)}")
    mm = import_module("openmm")
    if not (8, 6) <= tuple(map(int, mm.__version__.split(".")[:2])) < (9, 0):
        raise m26._Unavailable("Use OpenMM >=8.6,<9.")
    platforms = {
        mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())
    }
    if not {"Reference", "CPU"} <= platforms:
        raise m26._Unavailable("Require OpenMM Reference and CPU platforms.")
    import_module("scipy.stats")
    return {"scipy": import_module("scipy").__version__, "OpenMM": mm.__version__}


def _measure(folder: Path, record: dict[str, Any]) -> None:
    result: dict[str, Any] = {}
    record["routes"] = result
    with (folder / "samples.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            (
                "engine",
                "seed",
                "step",
                "time_fs",
                "retained",
                "kinetic_kJ_mol",
                "temperature_K",
                "native_K",
            )
        )
        for name, label in ROUTES.items():
            traces = {}
            evidence = {}
            for seed in SEEDS:
                path = folder / f"{name}-{seed}"
                rows, source = (
                    _reference(seed, path)
                    if name == "OpenMM"
                    else _native(name, seed, path)
                )
                traces[seed] = rows
                evidence[seed] = source
                for i, row in enumerate(rows):
                    writer.writerow(
                        (
                            name,
                            seed,
                            row.step,
                            row.step * DT_FS,
                            int(i >= SKIP),
                            row.kinetic,
                            row.temperature,
                            row.native,
                        )
                    )
            info = analyse(name, traces)
            for run in info["replicas"]:
                run.update(evidence[run["seed"]])
            result[name] = {"route": label, **info}
    with (folder / "summary.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            (
                "engine",
                "mean_K",
                "replica_sem_K",
                "sd_K",
                "cdf_distance",
                "status",
                "warning_count",
            )
        )
        for name, info in result.items():
            writer.writerow(
                (
                    name,
                    info["mean_K"],
                    info["replica_sem_K"],
                    info["sd_K"],
                    info["cdf_distance"],
                    info["status"],
                    len(info["warnings"]),
                )
            )
    record["csv_sha256"] = {f: m26._sha(folder / f) for f in ("samples.csv", "summary.csv")}
    statuses = {r["status"] for r in result.values()}
    record["status"] = (
        "FAIL" if "FAIL" in statuses else "REVIEW" if "REVIEW" in statuses else "PASS"
    )


def report(folder: Path) -> dict[str, Any]:
    """Require five complete, distinct seeded histories per route."""
    inputs = _inputs(bath(SEEDS[0]))
    record: dict[str, Any] = {
        "schema": "kidepolku.benchmark.m27.v1",
        "scope": "Kinetic marginal only. OpenMM Ar NVT is a developer reference.",
        "units": "K and kJ/mol of simulation cells. LAMMPS kcal/mol x 4.184.",
        "statistics": "Equal replica weights, population SD, two-sided CDF distance, across-seed SEM and 95% Student interval (df=4) only if all five starts are unflagged.",
        "runner_sha256": m26._sha(Path(__file__)),
        "m26_sha256": m26._sha(Path(m26.__file__)),
        "python": platform.python_version(),
        "kidepolku": kp.__version__,
        "system": platform.system(),
        "architecture": platform.machine(),
        "protocol": {
            "atoms": 216,
            "mass_g_mol": 39.948,
            "box_nm": inputs["box_nm"],
            "potential": inputs["potential"],
            "seeds": SEEDS,
            "timestep_fs": DT_FS,
            "steps": STEPS,
            "sample_every_steps": EVERY,
            "discard_through_step": CLOCK[SKIP - 1],
            "samples_per_replica": len(CLOCK) - SKIP,
            "degrees_of_freedom": DOF,
            "R_kJ_mol_K": R,
            "target_K": TARGET,
            "expected_sd_K": EXPECTED_SD,
            "diagnostic": "V05 on each retained T and (T - 85 K)^2, corrected half-window drift screen",
            "coupling_ps": 0.1,
            "openmm_friction_per_ps": 10,
        },
        "limits": {
            "mean_K": MEAN_LIMIT,
            "relative_sd": SD_LIMIT,
            "cdf_distance": CDF_LIMIT,
            "native_temperature_K": TEMP_ATOL,
        },
    }
    try:
        record["revision"] = m26._revision()
        record["providers"] = _providers()
        _measure(folder, record)
        if record["revision"] != m26._revision():
            raise ValueError("Revision changed during comparison.")
    except (m26._Unavailable, ImportError) as exc:
        record.update(status="UNVERIFIED", reason=str(exc))
    except (
        OSError,
        ValueError,
        RuntimeError,
        ArithmeticError,
        KeyError,
        subprocess.CalledProcessError,
    ) as exc:
        record.update(status="FAIL", reason=str(exc))
    return record


def main(argv: list[str] | None = None) -> int:
    """Save native runs, complete kinetic series and all diagnostic warnings."""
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
    print(f"M27 {data['status']}  {output}  SHA-256 {m26._sha(output)}")
    if "reason" in data:
        print(data["reason"], file=sys.stderr)
    for r in data.get("routes", {}).values():
        print(
            f"{r['route']}  {r['status']}  mean {r['mean_K']:.4f} K, replica SEM {r['replica_sem_K']:.4f} K, SD {r['sd_K']:.4f} K, D {r['cdf_distance']:.4f}"
        )
        for msg in r["warnings"]:
            print(f"  {msg}")
    return {"PASS": 0, "FAIL": 1, "UNVERIFIED": 2, "REVIEW": 3}[data["status"]]


if __name__ == "__main__":
    raise SystemExit(main())
