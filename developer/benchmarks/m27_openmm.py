"""Extend the flagged M27 trace separately from five preselected fresh starts."""

import argparse
import csv
import json
import math
import platform
import statistics
from importlib import import_module
from pathlib import Path
from typing import Any

import m26
import m27

import kidepolku as kp

FRESH = (1049, 1237, 1543, 1877, 2081)
STEPS = 32_000


def inspect_window(values: list[float]) -> dict[str, Any]:
    """Apply the original two diagnostics, with no adaptive change in burn-in."""
    return dict(
        **m27.shape(values),
        temperature_K=m27._window(values, kp.K),
        squared_deviation_K2=m27._window([(x - m27.TARGET) ** 2 for x in values], kp.K**2),
    )


def compare(root: Path) -> dict[str, Any]:
    """Cross-read raw velocities and compare the old clock to a native XML replay."""
    revision = m26._revision()
    scripts = [Path(m26.__file__), Path(m27.__file__), Path(__file__)]
    hashes = {p.name: m26._sha(p) for p in scripts}
    root.mkdir(parents=True, exist_ok=False)
    np = import_module("numpy")
    reference, evidence = m27._reference(42, root / "reference")
    traces = {}
    records = []
    clock = range(0, STEPS + 1, m27.EVERY)
    with (root / "samples.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            ["seed", "step", "time_fs", "temperature_K", "internal_kinetic_kJ_mol"]
        )
        for seed in (42, *FRESH):
            folder = root / str(seed)
            adapter = kp.OpenMM.langevin_middle(directory=folder, every=m27.EVERY)
            run = m27.bath(seed).run(STEPS, adapter)
            info = json.loads((folder / "provenance.json").read_bytes())
            raw = "velocities_nm_ps.npy"
            m27._verify_files(
                folder,
                info["sha256"],
                [
                    raw,
                    "integrator.xml",
                    "thermo.csv",
                    "trajectory.dcd",
                    "trajectory.dcd.atoms.json",
                ],
            )
            data = np.load(folder / raw, allow_pickle=False)
            if (
                data.shape != (len(clock), 216, 3)
                or info["seed"] != seed
                or info["noise_seed"] != seed + 10000
                or info["friction_per_ps"] != 10
                or info["degrees_of_freedom"] != m27.DOF
                or info["platform"] != "CPU"
                or info["sample_every"] != m27.EVERY
                or info["integrator"] != "LangevinMiddleIntegrator"
            ):
                raise ValueError("Unexpected M27 bath, clock or saved velocity shape.")
            values = []
            errors = []
            for step, row, v in zip(clock, run.thermo, data, strict=True):
                temp = row.temperature.to(kp.K).value
                energy = m27.internal_kinetic(v.tolist())
                errors.append(abs(temp - 2 * energy / (m27.R * m27.DOF)))
                if (
                    step != row.step
                    or errors[-1] > 1e-10
                    or not math.isclose(
                        energy, row.kinetic_energy.to(kp.kJ_per_mol).value, rel_tol=1e-12
                    )
                ):
                    raise ValueError("Bad sample clock or projected kinetic energy.")
                values.append(temp)
                writer.writerow([seed, step, step * m27.DT_FS, temp, energy])
            if seed == 42:
                prefix = values[: len(m27.CLOCK)]
                prefix_error = max(
                    abs(t - r.temperature) for t, r in zip(prefix, reference, strict=True)
                )
                original = inspect_window(prefix[m27.SKIP :])
            traces[seed] = values[m27.SKIP :]
            records.append(
                dict(
                    seed=seed,
                    version=info["version"],
                    velocity_sha256=info["sha256"][raw],
                    max_reconstruction_error_K=max(errors),
                    **inspect_window(traces[seed]),
                )
            )
            print(seed, records[-1]["mean_K"], flush=True)
    if len({tuple(trace) for trace in traces.values()}) != len(traces):
        raise ValueError("Duplicate history.")
    metrics = m27.shape([x for s in FRESH for x in traces[s]])
    checks = m27._screens(metrics)
    means = [statistics.fmean(traces[s]) for s in FRESH]
    sem = statistics.stdev(means) / math.sqrt(len(FRESH))
    needs_review = sem == 0 or any(
        r[k]["warnings"]
        for r in records[1:]
        for k in ("temperature_K", "squared_deviation_K2")
    )
    if revision != m26._revision() or any(m26._sha(p) != hashes[p.name] for p in scripts):
        raise ValueError("Revision or benchmark changed during measurement.")
    return dict(
        schema="kidepolku.benchmark.m27.openmm.v1",
        revision=revision,
        scripts_sha256=hashes,
        samples_sha256=m26._sha(root / "samples.csv"),
        system=platform.system(),
        architecture=platform.machine(),
        python=platform.python_version(),
        kidepolku=kp.__version__,
        native_reference=evidence,
        max_native_prefix_error_K=prefix_error,
        seed_42_original_window=original,
        seed_42_extended=records[0],
        fresh=dict(
            seeds=FRESH,
            **metrics,
            replica_sem_K=sem,
            screens=checks,
            status="FAIL"
            if not all(checks.values())
            else "REVIEW"
            if needs_review
            else "PASS",
            replicas=records[1:],
        ),
        steps=STEPS,
        discard_through_step=4000,
        samples_per_window=len(clock) - m27.SKIP,
        sample_every_steps=m27.EVERY,
        timestep_fs=m27.DT_FS,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    folder = parser.parse_args().directory
    report = compare(folder)
    (folder / "report.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print("Fresh starts:", report["fresh"]["status"])
    print("Same-build prefix difference (K):", report["max_native_prefix_error_K"])
