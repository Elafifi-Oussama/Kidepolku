"""Checked OpenMM checkpoints for a trusted, isolated protein in water."""

from __future__ import annotations

import hashlib
import io
import json
import math
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import Any

from ._complex_extension import _runtime
from ._complex_stability import _screen
from ._engine import fresh
from ._minimum import MinimumReport
from .academic import Result
from .lammps.parse import Thermo
from .openmm_backend import ProteinRun, _sample_npt
from .units import K, bar, fs, kg, kJ_per_mol, m, nm, ps

Data = dict[str, Any]
_SHARED = {
    "protein.pdb",
    "preparation.json",
    "solvated.pdb",
    "minimized.xml",
    "npt.xml",
    "integrator.xml",
}
_OUTPUTS = {"npt.dcd", "npt.csv", "final.xml", "restart.chk", "measurements.json"}
_START = {"initial.xml", "system.xml", "nvt.xml", "after-nvt.xml"}
_METRICS = {
    "temperature": K,
    "pressure": bar,
    "potential_energy": kJ_per_mol,
    "kinetic_energy": kJ_per_mol,
    "total_energy": kJ_per_mol,
    "density": kg / m**3,
    "volume": nm**3,
    "ca_rmsd": nm,
}


def _file(root: Path, name: str) -> Path:
    p = root / name
    if root.is_symlink() or p.is_symlink() or not p.is_file():
        raise ValueError(f"Missing or linked protein checkpoint artifact: {name}.")
    return p


def _bytes(root: Path, info: Data, name: str) -> bytes:
    raw = _file(root, name).read_bytes()
    if hashlib.sha256(raw).hexdigest() != info["sha256"][name]:
        raise ValueError(f"Protein checkpoint hash mismatch for {name}.")
    return raw


def _read(root: Path, expected: str | None = None) -> tuple[Data, str]:
    raw = _file(root, "provenance.json").read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if expected is not None and digest != expected:
        raise ValueError("The protein run record changed. Review the trusted original.")
    info: Data = json.loads(raw)
    if (
        not isinstance(info, dict)
        or not isinstance(info.get("checkpoint"), dict)
        or info["checkpoint"].get("schema") != "protein-npt-v1"
    ):
        raise ValueError(
            "A completed prepared-chain NPT run with a native checkpoint is required."
        )
    cp = info["checkpoint"]
    block = cp["block"]
    r = info["preparation"]
    steps = info["npt_steps"]
    parent = cp["parent"]
    required = _SHARED | _OUTPUTS | ({"resume.xml"} if block else _START)
    if set(info["sha256"]) != required:
        raise ValueError("Incomplete protein checkpoint inventory.")
    for name in sorted(required):
        with _file(root, name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != info["sha256"][name]:
                raise ValueError(f"Protein checkpoint hash mismatch for {name}.")
    if (
        info["engine"] != "OpenMM"
        or info["reviewed"] is not True
        or info["platform"] != "CPU"
        or info["properties"] != {"Threads": "1", "DeterministicForces": "true"}
        or info["sample_every"] != 5
        or info["barostat_interval"] != 25
        or info["langevin_seed"] != r["seed"] + 1
        or info["barostat_seed"] != r["seed"] + 2
        or type(cp["start_step"]) is not int
        or type(cp["end_step"]) is not int
        or not 1 <= cp["start_step"] < cp["end_step"] <= 2147483642
        or type(steps) is not int
        or steps % 5
        or not 25 <= steps <= (5000 if block else 1000)
        or type(block) is not int
        or block < 0
        or cp["end_step"] != cp["start_step"] + steps
        or info["build"] != r["openmm_build"]
        or info["nvt_steps"] != (0 if block else r["nvt_steps"])
        or any(info[k] != r[k] for k in ("seed", "target_K", "target_bar", "timestep_fs"))
        or any(
            info["sha256"][name] != r[key + "_sha256"]
            for name, key in (
                ("protein.pdb", "prepared"),
                ("preparation.json", "preparation"),
                ("solvated.pdb", "solvated"),
            )
        )
        or (
            not block
            and (
                parent is not None
                or cp["start_step"] != r["nvt_steps"]
                or steps != r["npt_steps"]
                or info["sha256"]["system.xml"] != r["system_sha256"]
            )
        )
        or (
            block
            and (
                not parent
                or parent["block"] != block
                or parent["start_step"] != cp["start_step"]
                or parent["end_step"] != cp["end_step"]
                or parent["steps"] != steps
                or steps % 25
                or parent["mode"] != "checkpoint"
                or parent["every"] != 5
                or parent["target_K"] != r["target_K"]
                or parent["target_bar"] != r["target_bar"]
                or parent["reference_sha256"] != info["sha256"]["minimized.xml"]
            )
        )
    ):
        raise ValueError("Inconsistent protein checkpoint protocol or clock.")
    return info, digest


def _decode(root: Path, info: Data, digest: str) -> ProteinRun:
    series = json.loads(_bytes(root, info, "measurements.json"))
    cp = info["checkpoint"]
    steps = list(range(cp["start_step"] + 5, cp["end_step"] + 1, 5))
    dt = info["timestep_fs"]
    metrics = series["metrics"]
    if (
        series["steps"] != steps
        or series["times_ps"] != [(step * dt * fs).to(ps).value for step in steps]
        or set(metrics) != set(_METRICS)
        or series["npt_spring_kJ_mol_nm2"] != 0
    ):
        raise ValueError("Unexpected NPT measurements, restraint or sample clock.")
    for key, unit in _METRICS.items():
        entry = metrics[key]
        values = entry["values"]
        if (
            entry["unit"] != str(unit)
            or len(values) != len(steps)
            or not all(math.isfinite(x) for x in values)
            or entry["mean"] != math.fsum(values) / len(values)
        ):
            raise ValueError(f"Inconsistent series for {key}.")
    results = []
    for (key, unit), saved in zip(list(_METRICS.items())[:6], info["results"], strict=True):
        entry = metrics[key]
        sem = entry["sem"]
        if (
            saved["name"].lower().replace(" ", "_") != key
            or saved["unit"] != str(unit)
            or saved["value"] != entry["mean"]
            or saved["uncertainty"] != sem
        ):
            raise ValueError(f"Stale summary for {key}.")
        results.append(
            Result(
                saved["name"],
                entry["mean"] * unit,
                None if sem is None else sem * unit,
                saved["method"],
            )
        )
    thermo = tuple(
        Thermo(
            step,
            *(metrics[key]["values"][i] * unit for key, unit in list(_METRICS.items())[:5]),
        )
        for i, step in enumerate(steps)
    )
    minimum = info["minimization"]
    f = kJ_per_mol / nm
    objective = minimum["last_objective_rms_kJ_mol_nm"]
    stop = MinimumReport(
        minimum["status"],
        minimum["force_rms_kJ_mol_nm"] * f,
        None if objective is None else objective * f,
        tuple(minimum["iterations_per_pass"]),
        minimum["constraints"],
        minimum["max_iterations"],
        minimum["tolerance_kJ_mol_nm"] * f,
    )
    return ProteinRun(
        root,
        root / "npt.dcd",
        *results,
        thermo=thermo,
        timestep=dt * fs,
        measurements=series,
        minimization=stop,
        _record_sha256=digest,
    )


def _checked(root: Path, expected: str | None = None) -> tuple[ProteinRun, Data]:
    try:
        info, digest = _read(root, expected)
        return _decode(root, info, digest), info
    except (KeyError, TypeError, IndexError, json.JSONDecodeError) as exc:
        raise ValueError("Invalid protein checkpoint record or measurements.") from exc


def reopen(root: Path) -> ProteinRun:
    """Read trusted data and validate the run without deserializing native objects."""
    return _checked(root.absolute())[0]


def _plan(run: ProteinRun, steps: int) -> tuple[ProteinRun, Data, Data]:
    if type(steps) is not int or not 25 <= steps <= 5000 or steps % 25:
        raise ValueError("Choose 25–5,000 additional NPT steps in multiples of 25.")
    saved, info = _checked(run.directory, run._record_sha256)
    cp = info["checkpoint"]
    start = cp["end_step"]
    if info["npt_steps"] % 25:
        raise ValueError("Resume only after complete 25-step barostat intervals.")
    if start + steps > 2147483642:
        raise ValueError("DCD step range exceeded.")
    plan = dict(
        block=cp["block"] + 1,
        start_step=start,
        end_step=start + steps,
        steps=steps,
        every=5,
        additional_ps=steps * info["timestep_fs"] / 1000,
        target_K=info["target_K"],
        target_bar=info["target_bar"],
        parent_sha256=saved._record_sha256,
        parent_checkpoint_sha256=info["sha256"]["restart.chk"],
        parent_state_sha256=info["sha256"]["final.xml"],
        reference_sha256=info["sha256"]["minimized.xml"],
        mode="checkpoint",
    )
    return saved, info, plan


def review(run: ProteinRun, steps: int) -> Data:
    """Review the parent record and requested extension before execution."""
    return _plan(run, steps)[2]


def _restore(root: Path, info: Data, plan: Data) -> tuple[Any, Any, dict[str, bytes]]:
    try:
        mm, app, np = map(import_module, ("openmm", "openmm.app", "numpy"))
    except ImportError as exc:
        raise RuntimeError(
            "Install the matching kidepolku[openmm] runtime to resume."
        ) from exc
    if (
        version("openmm") != info["version"]
        or mm.version.full_version != info["build"]
        or _runtime(mm) != info["checkpoint"]["runtime"]
    ):
        raise ValueError(
            "Incompatible checkpoint runtime. Use the same OpenMM build, CPU platform and hardware."
        )
    u = mm.unit
    files = {name: _bytes(root, info, name) for name in _SHARED}
    system = mm.XmlSerializer.deserialize(files["npt.xml"].decode())
    integrator = mm.XmlSerializer.deserialize(files["integrator.xml"].decode())
    state = mm.XmlSerializer.deserialize(_bytes(root, info, "final.xml").decode())
    minimized = mm.XmlSerializer.deserialize(files["minimized.xml"].decode())
    topology = app.PDBFile(io.StringIO(files["solvated.pdb"].decode())).topology
    r = info["preparation"]
    n = system.getNumParticles()
    controls = [f for f in system.getForces() if "Barostat" in type(f).__name__]
    if (
        n != topology.getNumAtoms()
        or n != r["total_atoms"]
        or not system.usesPeriodicBoundaryConditions()
        or info["degrees_of_freedom"] != 3 * n - system.getNumConstraints() - 3
        or len(controls) != 1
        or not isinstance(controls[0], mm.MonteCarloBarostat)
        or not isinstance(integrator, mm.LangevinMiddleIntegrator)
        or [a.index for a in topology.atoms() if a.name == "CA" and a.element.symbol == "C"]
        != r["ca_indices"]
    ):
        raise ValueError("Inconsistent checkpoint topology, system or controls.")
    control = controls[0]
    if (
        control.getFrequency() != 25
        or info["barostat_interval"] != 25
        or control.getDefaultTemperature().value_in_unit(u.kelvin) != r["target_K"]
        or control.getDefaultPressure().value_in_unit(u.bar) != r["target_bar"]
        or integrator.getTemperature().value_in_unit(u.kelvin) != r["target_K"]
        or integrator.getStepSize().value_in_unit(u.femtosecond) != r["timestep_fs"]
        or integrator.getFriction().value_in_unit(u.picosecond**-1) != 1
        or integrator.getConstraintTolerance() != 1e-5
        or integrator.getRandomNumberSeed() != r["seed"] + 1
        or control.getRandomNumberSeed() != r["seed"] + 2
    ):
        raise ValueError("Checkpoint thermostat, barostat or timestep changed.")
    sim = app.Simulation(
        topology,
        system,
        integrator,
        mm.Platform.getPlatformByName("CPU"),
        info["properties"],
    )
    try:
        sim.context.loadCheckpoint(_bytes(root, info, "restart.chk"))
    except mm.OpenMMException as exc:
        raise ValueError(
            "OpenMM rejected the native checkpoint. Check build, platform and hardware."
        ) from exc
    restored = sim.context.getState(
        getPositions=True, getVelocities=True, getParameters=True
    )
    params = dict(restored.getParameters())
    if (
        restored.getStepCount() != plan["start_step"]
        or state.getStepCount() != plan["start_step"]
        or restored.getTime() != state.getTime()
        or not math.isclose(
            restored.getTime().value_in_unit(u.picosecond),
            plan["start_step"] * r["timestep_fs"] / 1000,
            abs_tol=1e-10,
        )
        or params != dict(state.getParameters())
        or params.get(control.Pressure()) != r["target_bar"]
        or params.get(control.Temperature()) != r["target_K"]
        or params.get("k_ca", 0) != 0
        or ("k_ca" in params) != (r["ca_spring_kJ_mol_nm2"] is not None)
    ):
        raise ValueError(
            "Restored checkpoint clock, targets or restraints differ from the parent."
        )
    for method, unit in (
        ("getPositions", u.nanometer),
        ("getVelocities", u.nanometer / u.picosecond),
        ("getPeriodicBoxVectors", u.nanometer),
    ):
        original = getattr(state, method)(asNumpy=True).value_in_unit(unit)
        loaded = getattr(restored, method)(asNumpy=True).value_in_unit(unit)
        if not np.isfinite(loaded).all() or not np.array_equal(original, loaded):
            raise ValueError(
                "Restored checkpoint positions, velocities or box differ from the parent."
            )
    reference = minimized.getPositions(asNumpy=True).value_in_unit(u.nanometer)[
        r["ca_indices"], :
    ]
    return sim, reference, files


def extend(
    run: ProteinRun, steps: int, reviewed: bool, directory: str | Path | None
) -> ProteinRun:
    """Restore a checkpoint without any fallback to new velocities or random seeds."""
    if reviewed is not True:
        raise ValueError("Review the checkpoint and requested NPT time before extending.")
    saved, info, plan = _plan(run, steps)
    if Path(directory or ".").resolve().is_relative_to(saved.directory.resolve()):
        raise ValueError("Choose a separate output directory outside the parent run.")
    sim, reference, files = _restore(saved.directory, info, plan)
    out = fresh(directory, "protein-npt")
    for name, raw in files.items():
        (out / name).write_bytes(raw)
    sim.saveState(str(out / "resume.xml"))
    r = info["preparation"]
    return _sample_npt(
        sim,
        out,
        r,
        saved.minimization,
        steps=steps,
        nvt_steps=0,
        check="Verified native NPT checkpoint. No minimization, heating or reseeding.",
        temp=r["target_K"],
        pressure=r["target_bar"],
        timestep=r["timestep_fs"],
        seed=r["seed"],
        ca_frames=[reference],
        bias=None,
        parent=plan,
    )


def verified_blocks(
    blocks: tuple[ProteinRun, ...], discard: int
) -> list[tuple[ProteinRun, Data]]:
    """Bind all summaries and trajectories to one consecutive chain of checkpoints."""
    if type(discard) is not int or discard < 0:
        raise ValueError("Discard a nonnegative integer count of NPT observations.")
    previous: Data | None = None
    verified: list[tuple[ProteinRun, Data]] = []
    for block in blocks:
        saved, info = _checked(block.directory, block._record_sha256)
        cp = info["checkpoint"]
        parent = cp["parent"]
        if previous is not None and (
            not parent
            or parent["parent_sha256"] != verified[-1][0]._record_sha256
            or parent["parent_checkpoint_sha256"] != previous["sha256"]["restart.chk"]
            or parent["parent_state_sha256"] != previous["sha256"]["final.xml"]
            or cp["block"] != previous["checkpoint"]["block"] + 1
            or cp["runtime"] != previous["checkpoint"]["runtime"]
            or cp["start_step"] != previous["checkpoint"]["end_step"]
            or info["preparation"] != previous["preparation"]
            or any(info["sha256"][n] != previous["sha256"][n] for n in _SHARED)
        ):
            raise ValueError(
                "Select consecutive blocks from one protein NPT trajectory in time order."
            )
        previous = info
        verified.append((saved, info))
    if sum(len(run.thermo) for run, _ in verified) - discard < 2:
        raise ValueError("Retain at least two NPT observations.")
    return verified


def window(blocks: tuple[ProteinRun, ...], discard: int) -> Data:
    """Recheck file identity and ancestry before evaluating one statistical window."""
    ids: list[str] = []
    steps: list[int] = []
    times: list[float] = []
    series: dict[str, list[float]] = {key: [] for key in _METRICS}
    verified = verified_blocks(blocks, discard)
    previous = verified[-1][1]
    for saved, _ in verified:
        ids.append(saved._record_sha256)
        steps.extend(saved.measurements["steps"])
        times.extend(saved.measurements["times_ps"])
        for key in _METRICS:
            series[key].extend(saved.measurements["metrics"][key]["values"])
    targets = {"temperature": previous["target_K"], "pressure": previous["target_bar"]}
    metrics = {
        key: _screen(
            [v * unit for v in series[key][discard:]],
            5 * previous["timestep_fs"] * fs,
            targets.get(key),
        )
        for key, unit in _METRICS.items()
    }
    return dict(
        block_sha256=ids,
        discarded_samples=discard,
        steps=steps[discard:],
        times_ps=times[discard:],
        frames=len(steps) - discard,
        metrics=metrics,
        limits="One correlated NPT trajectory. A quiet window cannot establish equilibrium or protein stability.",
    )
