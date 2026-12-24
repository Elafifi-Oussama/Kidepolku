"""Shifted Lennard-Jones with synchronized NVE or explicit Langevin-middle NVT."""

from __future__ import annotations

import math
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from .openmm_backend import OpenMMLangevin

from ._dcd import finish_map, write_frame, write_labels
from ._engine import Dynamics, fresh
from ._portable import finish, initial_state
from .ensembles import NVT
from .lammps.parse import Thermo
from .lammps.real import per_cell
from .simulation import Simulation
from .units import K, Pa, kJ_per_mol, nm, ps


def _internal_energy(v: Any, mass: float) -> float:
    """Project out translation on a copy for the 3N-3 kinetic observable only."""
    np = import_module("numpy")
    if not np.isfinite(v).all():
        raise ValueError("Nonfinite OpenMM velocities.")
    return float(0.5 * mass * np.sum((v - v.mean(axis=0)) ** 2))


def execute(
    sim: Simulation,
    steps: int,
    directory: str | Path | None,
    *,
    bath: OpenMMLangevin | None = None,
) -> Dynamics:
    """Integrate a common shifted pair potential with the explicitly selected clock."""
    state = initial_state(sim, steps, bath=bath)
    every = bath.every if bath is not None else 1
    if steps % every:
        raise ValueError("Choose steps divisible by the sampling stride.")
    try:
        mm = import_module("openmm")
        app = import_module("openmm.app")
    except ImportError as exc:
        raise RuntimeError("Install the optional 'kidepolku[openmm]' extra.") from exc

    platform = mm.Platform.getPlatformByName("CPU" if bath is not None else "Reference")
    output = fresh(directory, "openmm")
    u = mm.unit
    system = mm.System()
    a, b, c = state.box
    system.setDefaultPeriodicBoxVectors(
        mm.Vec3(a, 0, 0) * u.nanometer,
        mm.Vec3(0, b, 0) * u.nanometer,
        mm.Vec3(0, 0, c) * u.nanometer,
    )

    # Differentiate only the pair distances. The cutoff shift is a constant.
    # At scale=1, -dU/dscale equals the minimum-image sum of r_ij F_ij.
    lj = mm.CustomNonbondedForce(
        "4*epsilon*(x*(x-1)-xc*(xc-1));x=(sigma/(scale*r))^6;xc=(sigma/rc)^6"
    )
    lj.addGlobalParameter("epsilon", state.epsilon)
    lj.addGlobalParameter("sigma", state.sigma)
    lj.addGlobalParameter("rc", state.cutoff)
    lj.addGlobalParameter("scale", 1.0)
    lj.addEnergyParameterDerivative("scale")
    lj.setNonbondedMethod(lj.CutoffPeriodic)
    lj.setCutoffDistance(state.cutoff * u.nanometer)
    lj.setUseLongRangeCorrection(False)
    lj.setUseSwitchingFunction(False)
    system.addForce(lj)
    topology = app.Topology()
    topology.setUnitCellDimensions(mm.Vec3(a, b, c) * u.nanometer)
    chain = topology.addChain()
    for atom in sim.system.atoms():
        system.addParticle(state.mass * u.dalton)
        lj.addParticle([])
        topology.addAtom(atom.symbol, None, topology.addResidue(atom.symbol, chain))

    dt = state.dt * u.picosecond
    metadata: dict[str, Any] = {}
    velocities = None
    if bath is None:
        integrator = mm.CustomIntegrator(dt)
        integrator.addComputePerDof("v", "v+0.5*dt*f/m")
        integrator.addComputePerDof("x", "x+dt*v")
        integrator.addComputePerDof("v", "v+0.5*dt*f/m")
        context = mm.Context(system, integrator, platform)
        metadata["integrator"] = "velocity Verlet, synchronized velocities"
    else:
        ensemble = sim.ensemble
        assert isinstance(ensemble, NVT) and ensemble.temperature is not None
        assert ensemble.thermostat and ensemble.thermostat.coupling_time and sim.seed
        friction = 1 / ensemble.thermostat.coupling_time.to(ps).value
        integrator = mm.LangevinMiddleIntegrator(
            ensemble.temperature.to(K).value * u.kelvin, friction / u.picosecond, dt
        )
        integrator.setRandomNumberSeed(sim.seed + 10_000)
        options = {"Threads": "1", "DeterministicForces": "true"}
        context = mm.Context(system, integrator, platform, options)
        np = import_module("numpy")
        velocities = np.lib.format.open_memmap(
            output / "velocities_nm_ps.npy",
            mode="w+",
            dtype="<f8",
            shape=(steps // every + 1, len(state.positions), 3),
        )
        metadata.update(
            integrator="LangevinMiddleIntegrator",
            platform_properties={
                key: platform.getPropertyValue(context, key) for key in options
            },
            friction_per_ps=friction,
            noise_seed=integrator.getRandomNumberSeed(),
            velocities="velocities_nm_ps.npy, unprojected nm/ps, initialized at step zero, half-step thereafter",
            kinetic_method="Subtract equal-mass COM velocity for measurement only, 3N-3 degrees of freedom",
            limits="Staggered KE and position terms. Pressure and total energy are not synchronized.",
        )
    context.setPositions(state.positions * u.nanometer)
    context.setVelocities(state.velocities * u.nanometer / u.picosecond)

    def save(name: str, obj: Any) -> None:
        (output / name).write_text(mm.XmlSerializer.serialize(obj), encoding="utf-8")

    save("system.xml", system)
    save("integrator.xml", integrator)
    gas = u.MOLAR_GAS_CONSTANT_R.value_in_unit(u.kilojoules_per_mole / u.kelvin)
    dof = 3 * len(state.positions) - 3
    volume = math.prod(state.box) * nm**3
    rows = []
    trajectory = output / "trajectory.dcd"
    with (output / "trajectory.dcd.atoms.json").open("x", encoding="ascii") as mapping:
        write_labels(
            output, next(iter(sim.system.atoms())).symbol, state, mapping, stride=every
        )
        with trajectory.open("xb") as stream:
            dcd = app.DCDFile(stream, topology, dt, interval=every)
            for step in range(0, steps + 1, every):
                if step:
                    integrator.step(every)
                endpoint = step in (0, steps)
                obs = context.getState(
                    getPositions=True,
                    getVelocities=endpoint or bath is not None,
                    getForces=endpoint,
                    getEnergy=True,
                    getParameterDerivatives=True,
                    enforcePeriodicBox=False,
                )
                if bath is not None and (
                    obs.getStepCount() != step
                    or not math.isclose(
                        obs.getTime().value_in_unit(u.picosecond),
                        step * state.dt,
                        rel_tol=1e-9,
                        abs_tol=1e-9,
                    )
                ):
                    raise ValueError("OpenMM reporting clock mismatch.")
                if endpoint:
                    save("initial.xml" if step == 0 else "final.xml", obs)
                write_frame(
                    dcd,
                    mapping,
                    step,
                    obs.getPositions(asNumpy=True).value_in_unit(u.nanometer),
                    state.box,
                )
                if velocities is None:
                    ke = obs.getKineticEnergy().value_in_unit(u.kilojoules_per_mole)
                else:
                    v = obs.getVelocities(asNumpy=True).value_in_unit(
                        u.nanometer / u.picosecond
                    )
                    ke = _internal_energy(v, state.mass)
                    velocities[step // every] = v
                pe = obs.getPotentialEnergy().value_in_unit(u.kilojoules_per_mole)
                virial = -obs.getEnergyParameterDerivatives()["scale"]
                pressure = per_cell((2 * ke + virial) * kJ_per_mol) / (3 * volume)
                rows.append(
                    Thermo(
                        step,
                        (2 * ke / (dof * gas)) * K,
                        pressure.to(Pa),
                        pe * kJ_per_mol,
                        ke * kJ_per_mol,
                        (ke + pe) * kJ_per_mol,
                    )
                )
        finish_map(trajectory, mapping)
    if velocities is not None:
        velocities.flush()
        del velocities
    return finish(
        state,
        output,
        trajectory,
        rows,
        dict(
            engine="OpenMM",
            version=version("openmm"),
            build=mm.version.full_version,
            platform=platform.getName(),
            **metadata,
            degrees_of_freedom=dof,
            trajectory_unit="angstrom",
            trajectory_mapping="trajectory.dcd.atoms.json",
            trajectory_images="absolute from continuous OpenMM positions",
            pressure_method="(2 KE - dU(scale*r)/dscale at scale=1) / (3 V)",
        ),
        every=every,
    )
