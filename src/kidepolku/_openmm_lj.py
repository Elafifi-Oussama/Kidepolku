"""Portable shifted Lennard-Jones NVE on OpenMM's Reference platform."""

from __future__ import annotations

import math
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import Any

from ._dcd import finish_map, write_frame, write_labels
from ._engine import Dynamics, fresh
from ._portable import finish, initial_state
from .lammps.parse import Thermo
from .lammps.real import per_cell
from .simulation import Simulation
from .units import K, Pa, kJ_per_mol, nm


def execute(sim: Simulation, steps: int, directory: str | Path | None) -> Dynamics:
    """Integrate the shared initial condition with synchronized velocity Verlet."""
    state = initial_state(sim, steps)
    try:
        mm = import_module("openmm")
        app = import_module("openmm.app")
    except ImportError as exc:
        raise RuntimeError("Install the optional 'kidepolku[openmm]' extra.") from exc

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
    integrator = mm.CustomIntegrator(dt)
    integrator.addComputePerDof("v", "v+0.5*dt*f/m")
    integrator.addComputePerDof("x", "x+dt*v")
    integrator.addComputePerDof("v", "v+0.5*dt*f/m")
    platform = mm.Platform.getPlatformByName("Reference")
    context = mm.Context(system, integrator, platform)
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
        write_labels(output, next(iter(sim.system.atoms())).symbol, state, mapping)
        with trajectory.open("xb") as stream:
            dcd = app.DCDFile(stream, topology, dt)
            for step in range(steps + 1):
                if step:
                    integrator.step(1)
                endpoint = step in (0, steps)
                obs = context.getState(
                    getPositions=True,
                    getVelocities=endpoint,
                    getForces=endpoint,
                    getEnergy=True,
                    getParameterDerivatives=True,
                    enforcePeriodicBox=False,
                )
                if endpoint:
                    save("initial.xml" if step == 0 else "final.xml", obs)
                write_frame(
                    dcd,
                    mapping,
                    step,
                    obs.getPositions(asNumpy=True).value_in_unit(u.nanometer),
                    state.box,
                )
                ke = obs.getKineticEnergy().value_in_unit(u.kilojoules_per_mole)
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
            integrator="velocity Verlet, synchronized velocities",
            degrees_of_freedom=dof,
            trajectory_unit="angstrom",
            trajectory_mapping="trajectory.dcd.atoms.json",
            trajectory_images="absolute from continuous OpenMM positions",
            pressure_method="(2 KE - dU(scale*r)/dscale at scale=1) / (3 V)",
        ),
    )
