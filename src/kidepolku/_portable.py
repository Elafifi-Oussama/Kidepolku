"""A shared classical starting state, with explicit velocities in nm/ps."""

from __future__ import annotations

import csv
import math
import random
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from .openmm_backend import OpenMMLangevin

from ._engine import Dynamics, record
from .ensembles import NVE, NVT, Thermostat
from .feynman_hibbs import FeynmanHibbsLennardJones
from .lammps.analysis import summarize
from .lammps.parse import Thermo
from .lj import LennardJones
from .neon import NeonHellmann2021
from .report import Report
from .simulation import Simulation
from .units import K, Pa, e, g_per_mol, kJ_per_mol, nm, ps

Vector = tuple[float, float, float]
R = 0.00831446261815324


@dataclass(frozen=True)
class State:
    """The narrow common subset in nm, ps, g/mol and kJ/mol of simulation cells."""

    positions: tuple[Vector, ...]
    velocities: tuple[Vector, ...]
    mass: float
    box: Vector
    epsilon: float
    sigma: float
    cutoff: float
    dt: float
    steps: int
    metadata: dict[str, Any]


def validate(sim: Simulation, report: Report, *, langevin: bool = False) -> None:
    """Always fail closed outside the verified cross-engine protocol."""
    if sim.stress_every is not None:
        report.error(
            "portable.stress",
            "OpenMM and GROMACS do not support neon stress sampling.",
            "Use LAMMPS with neon M1 or M3.",
        )
        return
    if isinstance(sim.potential, NeonHellmann2021):
        report.error(
            "portable.m1",
            f"OpenMM and GROMACS do not implement the {sim.potential.model} neon model.",
            "Use LAMMPS with NVT at 30.26 K.",
        )
        return
    if isinstance(sim.potential, FeynmanHibbsLennardJones):
        report.error(
            "portable.fh2",
            "OpenMM and GROMACS do not implement FH2.",
            "Use LAMMPS with matching NVT temperature.",
        )
        return
    ensemble = sim.ensemble
    if langevin:
        if (
            not isinstance(ensemble, NVT)
            or not isinstance(ensemble.thermostat, Thermostat)
            or ensemble.thermostat.coupling_time is None
        ):
            report.error(
                "langevin.ensemble",
                "Langevin middle requires NVT and an explicit thermostat coupling time.",
                "Use NVT(85*K, Thermostat(100*fs)).",
            )
        if any(
            a.symbol != "Ar" or a.mass != 39.948 * g_per_mol for a in sim.system.atoms()
        ):
            report.error(
                "langevin.argon",
                "This Langevin protocol requires argon of mass 39.948 g/mol.",
                "Use neutral Ar atoms with the specified mass.",
            )
    elif (
        not isinstance(ensemble, NVE)
        or ensemble.shared_velocities is not True
        or ensemble.initial_temperature is None
    ):
        report.error(
            "portable.ensemble",
            "Only microcanonical dynamics with shared velocities is matched.",
            "Use NVE(initial_temperature=85*K, shared_velocities=True).",
        )
    atoms = list(sim.system.atoms())
    if (
        not 2 <= len(atoms) <= 99999
        or len(sim.system.molecules) != len(atoms)
        or atoms[0].mass is None
        or any(
            a.charge is None
            or a.charge != 0 * e
            or a.symbol != atoms[0].symbol
            or a.mass != atoms[0].mass
            for a in atoms
        )
    ):
        report.error(
            "portable.species",
            "Require 2 to 99999 independent neutral sites of one mass and species.",
            "Declare each mass and charge=0*e explicitly.",
        )
    lj = sim.potential
    if (
        type(lj) is not LennardJones
        or not lj.shift
        or lj.cutoff.to(nm).value * 2 >= min(sim.system.box.lengths_nm)
    ):
        report.error(
            "portable.model",
            "Require a shifted classical LJ cutoff strictly below half the smallest side.",
            "Use the argon preset in a sufficiently large periodic box.",
        )
    if type(sim.seed) is not int or not 1 <= sim.seed <= 900_000_000:
        report.error(
            "portable.seed",
            "A common velocity seed is required.",
            "Use an integer in [1, 900000000].",
        )
    if report.ok and langevin:
        report.passed(
            "langevin",
            "Shifted LJ argon, Langevin middle on CPU, no long-range correction.",
        )
    elif report.ok:
        report.passed(
            "portable",
            "Shifted LJ, identical starting velocities, no baths or long-range correction.",
        )


def shared_velocities(n: int, mass: float, temp: float, seed: int) -> tuple[Vector, ...]:
    """Draw one Gaussian set in nm/ps with zero momentum and exactly 3N-3 modes at temp."""
    rng = random.Random(seed)
    axes = []
    for _ in range(3):
        axis = [rng.gauss(0, 1) for _ in range(n)]
        mean = math.fsum(axis) / n
        axes.append([v - mean for v in axis])
    factor = math.sqrt(
        (3 * n - 3) * R * temp / (mass * math.fsum(v * v for axis in axes for v in axis))
    )
    return tuple(
        (x * factor, y * factor, z * factor) for x, y, z in zip(*axes, strict=True)
    )


def initial_state(
    sim: Simulation, steps: int, *, bath: OpenMMLangevin | None = None
) -> State:
    """Normalise one isotropic draw to zero COM momentum and 3N−3 kinetic DOFs."""
    from .provenance import _inputs

    if type(steps) is not int or steps <= 0:
        raise ValueError("Choose a positive integer number of steps.")
    report = sim.check(bath)
    if bath is None and (
        not isinstance(sim.ensemble, NVE) or not sim.ensemble.shared_velocities
    ):
        validate(sim, report)
    if not report.ok:
        raise ValueError(str(report))
    atoms = list(sim.system.atoms())
    lj = sim.potential
    assert isinstance(lj, LennardJones) and atoms[0].mass is not None
    assert isinstance(sim.ensemble, (NVT, NVE))
    target = (
        sim.ensemble.temperature
        if isinstance(sim.ensemble, NVT)
        else sim.ensemble.initial_temperature
    )
    assert target is not None
    mass = atoms[0].mass.to(g_per_mol).value
    temp = target.to(K).value
    assert type(sim.seed) is int
    velocities = shared_velocities(len(atoms), mass, temp, sim.seed)
    return State(
        tuple(a.coordinates_nm() for a in atoms),
        velocities,
        mass,
        sim.system.box.lengths_nm,
        lj.epsilon.to(kJ_per_mol).value,
        lj.sigma.to(nm).value,
        lj.cutoff.to(nm).value,
        sim.timestep.to(ps).value,
        steps,
        dict(
            inputs=_inputs(sim),
            seed=sim.seed,
            steps=steps,
            initial_velocities_nm_ps=velocities,
            check=str(report),
            degrees_of_freedom=3 * len(atoms) - 3,
            mode="local-execution",
        ),
    )


def finish(
    state: State,
    directory: Path,
    trajectory: Path,
    rows: list[Thermo],
    metadata: dict[str, Any],
    *,
    every: int = 1,
) -> Dynamics:
    """Check all step labels and preserve the common time series with units."""
    if (
        type(every) is not int
        or every <= 0
        or state.steps % every
        or len(rows) != state.steps // every + 1
        or any(r.step != i * every for i, r in enumerate(rows))
    ):
        raise ValueError(
            "Expected a complete regular thermo series including step zero and the final step."
        )
    if not trajectory.is_file() or not trajectory.stat().st_size:
        raise ValueError("Missing or empty trajectory.")
    with (directory / "thermo.csv").open("x", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(
            ("step", "K", "Pa", "potential_kJ_mol", "kinetic_kJ_mol", "total_kJ_mol")
        )
        for r in rows:
            energies = [
                q.to(kJ_per_mol).value
                for q in (r.potential_energy, r.kinetic_energy, r.total_energy)
            ]
            if not math.isclose(
                sum(energies[:2]),
                energies[2],
                abs_tol=1e-5 * max(1, abs(energies[0]), abs(energies[1])),
            ):
                raise ValueError("Inconsistent energy components.")
            writer.writerow(
                (r.step, r.temperature.to(K).value, r.pressure.to(Pa).value, *energies)
            )
    _, results = summarize(
        tuple(rows), thermo_every=every, equilibration_fraction=0.2, block_size=10
    )
    run = Dynamics(
        directory, trajectory, *results, thermo=tuple(rows), timestep=state.dt * ps
    )
    record(
        directory,
        {
            **state.metadata,
            **metadata,
            "sample_every": every,
            "discard_fraction": 0.2,
            "block_size": 10,
        },
        results,
    )
    return run
