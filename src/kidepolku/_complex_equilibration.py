"""Explicit staged 300 K NVT and isotropic NPT from a trusted complex startup."""

from __future__ import annotations

import gzip
from hashlib import sha256
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import Any

from ._complex_run import collect, save_xml
from ._complex_stability import _carry_ligand, checked
from ._complex_system import Assembly
from ._engine import fresh
from .complex_md import ComplexRun
from .units import Quantity, bar


def continue_run(
    run: ComplexRun,
    nvt: int,
    npt: int,
    every: int,
    pressure: Quantity,
    seed: int,
    reviewed: bool,
    directory: str | Path | None,
) -> ComplexRun:
    """Keep the saved coordinates and velocities, starting a new random stream."""
    if reviewed is not True:
        raise ValueError(
            "Review the parent startup and equilibration protocol before continuing."
        )
    if type(seed) is not int or not 1 <= seed < 2147483647:
        raise ValueError("Use a positive seed below 2147483647.")
    if (
        any(type(i) is not int or i < 1 for i in (nvt, npt, every))
        or nvt % every
        or npt % every
        or nvt < every
        or npt < max(25, 2 * every)
        or nvt + npt > 20000
        or (nvt + npt) // every > 200
    ):
        raise ValueError(
            "Use positive whole steps, a dividing stride, at least 25 NPT steps and two NPT samples, up to 20000 steps and 201 frames."
        )
    if not isinstance(pressure, Quantity) or not 0.1 <= pressure.to(bar).value <= 100:
        raise ValueError("Specify a target from 0.1 to 100 bar with units.")
    target = pressure.to(bar).value
    parent = checked(run)
    info = parent.provenance
    if (
        "equilibration" in info
        or info["versions"]["openmm"] != version("openmm")
        or version("openmm") != "8.6.1"
    ):
        raise ValueError("Start once from a verified OpenMM 8.6.1 startup.")
    mm, app = map(import_module, ("openmm", "openmm.app"))
    u = mm.unit

    def load(name: str) -> Any:
        raw = (parent.directory / name).read_bytes()
        if sha256(raw).hexdigest() != info["sha256"][name]:
            raise ValueError("Native object changed after review.")
        return mm.XmlSerializer.deserialize(gzip.decompress(raw).decode("utf-8"))

    state = load("final.xml.gz")
    system = load("system.xml.gz")
    top = app.PDBFile(str(parent.directory / "system.pdb")).topology
    n = system.getNumParticles()
    composition = info["system"]
    if (
        top.getNumAtoms() != n
        or n != composition["sites"]
        or system.getNumConstraints() != composition["constraints"]
        or state.getStepCount() != info["steps"]
        or not system.usesPeriodicBoundaryConditions()
        or any("Barostat" in type(f).__name__ for f in system.getForces())
    ):
        raise ValueError("Inconsistent parent system, ensemble or clock.")
    if seed in (info["thermostat_seed"], info["thermostat_seed"] - 1):
        raise ValueError("Choose new random streams for the continuation.")
    control = mm.MonteCarloBarostat(target * u.bar, 300 * u.kelvin, 0)
    control.setRandomNumberSeed(seed + 1)
    system.addForce(control)
    integrator = mm.LangevinMiddleIntegrator(
        300 * u.kelvin, 1 / u.picosecond, 1 * u.femtosecond
    )
    integrator.setRandomNumberSeed(seed)
    integrator.setConstraintTolerance(1e-6)
    ctx = mm.Context(
        system,
        integrator,
        mm.Platform.getPlatformByName("CPU"),
        {"Threads": "1", "DeterministicForces": "true"},
    )
    ctx.setState(state)
    ctx.setTime(0 * u.picosecond)
    ctx.setStepCount(0)
    initial = ctx.getState(getPositions=True, getVelocities=True, getEnergy=True)
    box = Assembly(
        system,
        top,
        initial.getPositions(),
        tuple(info["box_nm"]),
        composition["protein_sites"],
        composition["ligand_first_index"],
        composition,
    )
    out = fresh(directory, "equilibration")
    _carry_ligand(parent, out)
    save_xml(out, "initial", initial)
    save_xml(out, "system", system)
    save_xml(out, "integrator", integrator)
    stage = dict(
        parent_sha256=sha256((parent.directory / "complex.json").read_bytes()).hexdigest(),
        parent_state_sha256=info["sha256"]["final.xml.gz"],
        parent_time_ps=parent.samples[-1].time.value,
        nvt_steps=nvt,
        npt_steps=npt,
        target_K=300,
        target_bar=target,
        frequency=25,
        barostat_seed=seed + 1,
        pressure_method="OpenMM MonteCarloBarostat.computeCurrentPressure molecular virial",
        reference="Continuation step zero. Samples through the switch are NVT.",
    )
    details = dict(
        info,
        steps=nvt + npt,
        every=every,
        thermostat_seed=seed,
        equilibration=stage,
        review=dict(
            info["review"],
            protocol="OpenMM CPU, NVT then isotropic NPT, 300 K, 1 fs",
            limits="Short NVT and NPT conditioning. No equilibrium, stability or affinity claim.",
        ),
    )
    return collect(ctx, box, out, initial, details, control)
