"""Fixed-model NPT blocks using OpenMM's portable State and native checkpoints."""

from __future__ import annotations

import gzip
import math
import platform
import sys
from hashlib import sha256
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import Any

from ._complex_run import collect, save_xml
from ._complex_stability import _carry_ligand, checked
from ._complex_system import Assembly
from ._engine import fresh
from .complex_md import ComplexRun, Data


def _read(run: ComplexRun, name: str) -> bytes:
    path = run.directory / name
    raw = path.read_bytes()
    if path.is_symlink() or sha256(raw).hexdigest() != run.provenance["sha256"][name]:
        raise ValueError(f"Native artifact changed after review: {name}.")
    return raw


def _runtime(mm: Any) -> Data:
    return dict(
        openmm=mm.version.full_version,
        platform="CPU",
        threads=1,
        deterministic_forces=True,
        os=platform.system(),
        machine=platform.machine(),
        byte_order=sys.byteorder,
    )


def plan(run: ComplexRun, steps: int, every: int, seed: int | None) -> Data:
    """Bind the block and its clock to the preceding NPT state."""
    if (
        type(steps) is not int
        or type(every) is not int
        or every < 1
        or steps > 1_000_000
        or steps % every
        or not 2 <= steps // every <= 200
    ):
        raise ValueError(
            "Choose 2–200 samples with a dividing stride and at most 1,000,000 steps per block."
        )
    info = run.provenance
    if (
        not info.get("equilibration")
        or not run.samples
        or run.samples[-1].ensemble != "NPT"
    ):
        raise ValueError("Complete the NVT and NPT conditioning stages first.")
    stage = info["equilibration"]
    previous = info.get("extension")
    if previous:
        if seed is not None:
            raise ValueError("A native checkpoint restores the random stream. Omit seed.")
        if every != info["every"]:
            raise ValueError("Keep the preceding sample stride for a checkpoint restart.")
    elif (
        type(seed) is not int
        or not 1 <= seed < 2147483647
        or {seed, seed + 1}.intersection(
            {
                info["ion_seed"],
                info["velocity_seed"],
                info["thermostat_seed"],
                stage["barostat_seed"],
            }
        )
    ):
        raise ValueError(
            "Choose a fresh positive seed below 2147483647 for the first NPT extension."
        )
    start = run.samples[-1].step
    if start + steps > 2147483647:
        raise ValueError("DCD step range exceeded.")
    return dict(
        start_step=start,
        end_step=start + steps,
        steps=steps,
        every=every,
        seed=seed,
        temperature_K=stage["target_K"],
        pressure_bar=stage["target_bar"],
        mode="checkpoint" if previous else "state",
        parent_sha256=sha256((run.directory / "complex.json").read_bytes()).hexdigest(),
        parent_state_sha256=info["sha256"]["final.xml.gz"],
        parent_checkpoint_sha256=info["sha256"].get("restart.chk"),
        block=previous["block"] + 1 if previous else 1,
    )


def extend(
    run: ComplexRun,
    steps: int,
    every: int,
    seed: int | None,
    reviewed: bool,
    directory: str | Path | None,
) -> ComplexRun:
    """Write one new block. A failed block never replaces its parent."""
    if reviewed is not True:
        raise ValueError("Review the NPT state and the extra computation before extending.")
    spec = plan(run, steps, every, seed)
    parent = checked(run)
    info = parent.provenance
    stage = info["equilibration"]
    if info["versions"]["openmm"] != "8.6.1" or version("openmm") != "8.6.1":
        raise ValueError("This NPT continuation requires OpenMM 8.6.1.")
    mm, app, np = map(import_module, ("openmm", "openmm.app", "numpy"))
    u = mm.unit
    spec["runtime"] = _runtime(mm)
    resume = spec["mode"] == "checkpoint"
    if resume and info["extension"]["runtime"] != spec["runtime"]:
        raise ValueError(
            "Incompatible checkpoint runtime. Use the same OpenMM build, platform and hardware."
        )

    def xml(name: str) -> Any:
        return mm.XmlSerializer.deserialize(gzip.decompress(_read(parent, name)).decode())

    state = xml("final.xml.gz")
    system = xml("system.xml.gz" if resume else "system-npt.xml.gz")
    integrator = xml("integrator.xml.gz")
    top = app.PDBFile(str(parent.directory / "system.pdb")).topology
    n = system.getNumParticles()
    composition = info["system"]
    controls = [f for f in system.getForces() if "Barostat" in type(f).__name__]
    if (
        len(controls) != 1
        or not isinstance(controls[0], mm.MonteCarloBarostat)
        or not isinstance(integrator, mm.LangevinMiddleIntegrator)
        or not system.usesPeriodicBoundaryConditions()
        or top.getNumAtoms() != n
        or n != composition["sites"]
        or system.getNumConstraints() != composition["constraints"]
        or info["dof"] != 3 * n - system.getNumConstraints() - 3
        or state.getStepCount() != spec["start_step"]
    ):
        raise ValueError("Inconsistent NPT system, clock or controls.")
    control = controls[0]
    target = spec["pressure_bar"]
    if (
        control.getFrequency() != stage["frequency"]
        or stage["frequency"] != 25
        or control.getDefaultTemperature().value_in_unit(u.kelvin) != 300
        or integrator.getTemperature().value_in_unit(u.kelvin) != 300
        or spec["temperature_K"] != 300
        or integrator.getStepSize().value_in_unit(u.femtosecond) != 1
        or integrator.getFriction().value_in_unit(u.picosecond**-1) != 1
        or integrator.getConstraintTolerance() != 1e-6
        or not 0.1 <= target <= 100
        or control.getDefaultPressure().value_in_unit(u.bar) != target
        or integrator.getRandomNumberSeed() != info["thermostat_seed"]
        or control.getRandomNumberSeed() != stage["barostat_seed"]
    ):
        raise ValueError("The native NPT settings disagree with the protocol.")
    if seed is not None:
        integrator.setRandomNumberSeed(seed)
        control.setRandomNumberSeed(seed + 1)
    ctx = mm.Context(
        system,
        integrator,
        mm.Platform.getPlatformByName("CPU"),
        {"Threads": "1", "DeterministicForces": "true"},
    )
    if resume:
        try:
            ctx.loadCheckpoint(_read(parent, "restart.chk"))
        except mm.OpenMMException as e:
            raise ValueError(
                f"OpenMM rejected the native checkpoint. Use the same build and hardware: {e}"
            ) from e
    else:
        ctx.setState(state)
    initial = ctx.getState(getPositions=True, getVelocities=True, getEnergy=True)
    box_nm = initial.getPeriodicBoxVectors(asNumpy=True).value_in_unit(u.nanometer)
    if (
        initial.getStepCount() != spec["start_step"]
        or not math.isclose(
            initial.getTime().value_in_unit(u.picosecond),
            spec["start_step"] * 0.001,
            abs_tol=1e-10,
        )
        or ctx.getParameter(control.Pressure()) != target
        or ctx.getParameter(control.Temperature()) != 300
        or not np.allclose(box_nm, np.diag(stage["cells_nm"][-1]), atol=1e-10, rtol=0)
        or not np.array_equal(
            initial.getPositions(asNumpy=True).value_in_unit(u.nanometer),
            state.getPositions(asNumpy=True).value_in_unit(u.nanometer),
        )
        or not np.array_equal(
            initial.getVelocities(asNumpy=True).value_in_unit(u.nanometer / u.picosecond),
            state.getVelocities(asNumpy=True).value_in_unit(u.nanometer / u.picosecond),
        )
    ):
        raise ValueError(
            "Restored NPT positions, velocities, box, clock or targets differ from the parent."
        )
    top.setPeriodicBoxVectors(initial.getPeriodicBoxVectors())
    box = Assembly(
        system,
        top,
        initial.getPositions(),
        tuple(np.diag(box_nm).tolist()),
        composition["protein_sites"],
        composition["ligand_first_index"],
        composition,
    )
    out = fresh(directory, "npt")
    _carry_ligand(parent, out)
    save_xml(out, "initial", initial)
    save_xml(out, "system", system)
    save_xml(out, "integrator", integrator)
    reference = _read(parent, "reference.xml.gz" if resume else "initial.xml.gz")
    (out / "reference.xml.gz").write_bytes(reference)
    settings = dict(
        stage,
        nvt_steps=0,
        npt_steps=steps,
        barostat_seed=control.getRandomNumberSeed(),
        parent_sha256=spec["parent_sha256"],
        parent_state_sha256=spec["parent_state_sha256"],
        parent_time_ps=spec["start_step"] * 0.001,
        reference="Original conditioning step zero. Only new NPT frames are sampled.",
    )
    details = dict(
        info,
        steps=steps,
        every=every,
        box_nm=box.box,
        extension=spec,
        equilibration=settings,
        thermostat_seed=integrator.getRandomNumberSeed(),
        review=dict(
            info["review"],
            protocol="OpenMM CPU, continued NPT, 300 K, 1 fs",
            limits="An extension does not establish equilibrium, binding stability or independent replicas.",
        ),
    )
    return collect(ctx, box, out, initial, details, control)
