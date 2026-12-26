"""Run a simulation that Kidepolku wrote. This file needs only OpenMM and NumPy.

python run.py          all stages of model.json
python run.py verify   the energy of the starting structure, term by term
python run.py forces FILE [STAGE]
                       its energy and forces, with the native lines of a stage if named
"""

import copy
import json
import sys
from importlib import import_module
from pathlib import Path
from typing import Any

import numpy as np
import openmm as mm  # type: ignore[import-untyped,unused-ignore]

HERE = Path(__file__).resolve().parent
MODEL = json.loads((HERE / "model.json").read_text(encoding="utf-8"))
START = json.loads((HERE / "start.json").read_text(encoding="utf-8"))
R = 0.00831446261815324
GROUPS = {"nonbonded": 0, "bonds": 1, "angles": 2, "torsions": 3}


def build(charges: bool = True) -> Any:
    """Create the forces from the written parameters only."""
    rule = MODEL["nonbonded"]
    system = mm.System()
    a, b, c = MODEL["box"]
    system.setDefaultPeriodicBoxVectors((a, 0, 0), (0, b, 0), (0, 0, c))
    bonds, angles = mm.HarmonicBondForce(), mm.HarmonicAngleForce()
    torsions, pairs = mm.PeriodicTorsionForce(), mm.NonbondedForce()
    plain = not rule["shift"] and rule["mixing"] == "Lorentz-Berthelot"
    custom = None
    if not plain:
        sigma = "sqrt(s1*s2)" if rule["mixing"] == "geometric" else "(s1+s2)/2"
        offset = "-xc*(xc-1)" if rule["shift"] else ""
        custom = mm.CustomNonbondedForce(
            f"4*sqrt(e1*e2)*(x*(x-1){offset});x=(s/r)^6;xc=(s/rc)^6;s={sigma}"
        )
        custom.addGlobalParameter("rc", rule["cutoff"])
        custom.addPerParticleParameter("s")
        custom.addPerParticleParameter("e")
        custom.setNonbondedMethod(custom.CutoffPeriodic)
        custom.setCutoffDistance(rule["cutoff"])
        custom.setUseLongRangeCorrection(rule["tail"])
    pairs.setNonbondedMethod(pairs.PME if rule["pme"] else pairs.CutoffPeriodic)
    pairs.setCutoffDistance(rule["cutoff"])
    pairs.setUseDispersionCorrection(rule["tail"] and plain)
    pairs.setEwaldErrorTolerance(rule["accuracy"])
    first = 0
    for kind in MODEL["molecules"]:
        sites = kind["sites"]
        for _ in range(kind["count"]):
            for s in sites:
                system.addParticle(s["mass"])
                q = s["charge"] if charges else 0
                # OpenMM needs a positive sigma even where epsilon is zero.
                width = s["sigma"] or 0.1
                pairs.addParticle(q, width, s["epsilon"] if plain else 0)
                if custom:
                    custom.addParticle([width, s["epsilon"]])
            for i, j, r, k in kind["bonds"]:
                bonds.addBond(first + i, first + j, r, k)
            for i, j, end, degrees, k in kind["angles"]:
                angles.addAngle(first + i, first + j, first + end, np.radians(degrees), k)
            for i, j, k, m, n, phase, force in kind["torsions"]:
                members = (first + x for x in (i, j, k, m))
                torsions.addTorsion(*members, n, np.radians(phase), force)
            for i, j, r in kind["constraints"]:
                system.addConstraint(first + i, first + j, r)
            for i, j in kind["excluded"]:
                pairs.addException(first + i, first + j, 0, 1, 0)
            for i, j in kind["pairs14"]:
                p, q = sites[i], sites[j]
                mixed = (p["sigma"] + q["sigma"]) / 2
                if rule["mixing"] == "geometric":
                    mixed = (p["sigma"] * q["sigma"]) ** 0.5
                charge = rule["q14"] * p["charge"] * q["charge"] if charges else 0
                depth = rule["lj14"] * (p["epsilon"] * q["epsilon"]) ** 0.5
                pairs.addException(first + i, first + j, charge, mixed or 0.1, depth)
            if custom:
                for i, j in kind["excluded"] + kind["pairs14"]:
                    custom.addExclusion(first + i, first + j)
            first += len(sites)
    for name, force in (("bonds", bonds), ("angles", angles), ("torsions", torsions)):
        force.setForceGroup(GROUPS[name])
        system.addForce(force)
    system.addForce(pairs)
    if custom:
        system.addForce(custom)
    return system


def context_for(system: Any, integrator: Any) -> Any:
    """Use the CPU platform with the requested threads and repeatable forces."""
    platform = mm.Platform.getPlatformByName("CPU")
    options = {"Threads": str(MODEL["threads"]), "DeterministicForces": "true"}
    return mm.Context(system, integrator, platform, options)


def verify() -> None:
    """Write each energy term of the starting structure in kJ/mol."""
    found: dict[tuple[str, bool], float] = {}
    # A finer mesh than the run, so this tests the parameters and not the mesh.
    MODEL["nonbonded"]["accuracy"] = 1e-6
    for charges in (True, False):
        context = context_for(build(charges), mm.VerletIntegrator(0.001))
        context.setPositions(START["positions"])
        for name, group in GROUPS.items():
            energy = context.getState(getEnergy=True, groups={group}).getPotentialEnergy()
            found[(name, charges)] = energy.value_in_unit(mm.unit.kilojoule_per_mole)
    result = {k: found[(k, True)] for k in ("bonds", "angles", "torsions")}
    result["lennard-jones"] = found[("nonbonded", False)]
    result["coulomb"] = found[("nonbonded", True)] - found[("nonbonded", False)]
    result["version"] = mm.version.full_version
    (HERE / "verify.json").write_text(json.dumps(result, indent=1) + "\n")


def forces(file: str, stage: str = "") -> None:
    """Write the energy and the forces of the starting structure in kJ/mol and nm."""
    MODEL["nonbonded"]["accuracy"] = 1e-6
    system = build()
    if stage:
        sys.path.insert(0, str(HERE))
        import_module("native").add(mm, system, stage)
    context = context_for(system, mm.VerletIntegrator(0.001))
    context.setPositions(START["positions"])
    context.setVelocities(START["velocities"])
    state = context.getState(getEnergy=True, getForces=True)
    result = {
        "energy": state.getPotentialEnergy()._value,
        "forces": state.getForces(asNumpy=True)._value.tolist(),
    }
    (HERE / file).write_text(json.dumps(result) + "\n")


def integrator_for(stage: dict[str, Any]) -> Any:
    """Create the integrator that the stage names."""
    step = MODEL["timestep_ps"]
    target, tau = stage["temperature_K"], stage["coupling_ps"]
    if stage["thermostat"] == "nose-hoover":
        return mm.NoseHooverIntegrator(target, 1 / tau, step)
    if stage["thermostat"] == "langevin":
        return mm.LangevinMiddleIntegrator(target, 1 / tau, step)
    verlet = mm.CustomIntegrator(step)
    verlet.addPerDofVariable("before", 0)
    verlet.addUpdateContextState()
    verlet.addComputePerDof("v", "v+0.5*dt*f/m")
    verlet.addComputePerDof("x", "x+dt*v")
    verlet.addComputePerDof("before", "x")
    verlet.addConstrainPositions()
    verlet.addComputePerDof("v", "v+0.5*dt*f/m+(x-before)/dt")
    verlet.addConstrainVelocities()
    return verlet


def run() -> None:
    """Minimize if asked, then run each stage from the end of the one before."""
    symbols = [
        s["element"]
        for kind in MODEL["molecules"]
        for _ in range(kind["count"])
        for s in kind["sites"]
    ]
    system = build()
    mass = np.array([system.getParticleMass(i)._value for i in range(len(symbols))])
    degrees = 3 * len(symbols) - system.getNumConstraints() - 3
    positions, velocities, box = START["positions"], START["velocities"], None
    if MODEL["minimize"]:
        context = context_for(system, mm.VerletIntegrator(0.001))
        context.setPositions(positions)
        mm.LocalEnergyMinimizer.minimize(
            context, MODEL["minimize_force"], MODEL["minimize"]
        )
        positions = context.getState(getPositions=True).getPositions()
        velocities = None
    for number, stage in enumerate(MODEL["stages"], 1):
        parts = copy.deepcopy(system)
        # The remover also tells the thermostat that three modes are fixed.
        parts.addForce(mm.CMMotionRemover(1000))
        # With frequency zero the barostat only measures the pressure.
        barostat = mm.MonteCarloBarostat(
            stage["pressure_bar"] or 1.0,
            stage["temperature_K"],
            25 if stage["barostat"] else 0,
        )
        barostat.setRandomNumberSeed(MODEL["seed"] + 100 + number)
        parts.addForce(barostat)
        if (HERE / "native.py").is_file():
            sys.path.insert(0, str(HERE))
            import_module("native").add(mm, parts, stage["name"].split("-", 2)[2])
        integrator = integrator_for(stage)
        if stage["thermostat"] == "langevin":
            integrator.setRandomNumberSeed(MODEL["seed"] + number)
        context = context_for(parts, integrator)
        if box is not None:
            context.setPeriodicBoxVectors(*box)
        context.setPositions(positions)
        if velocities is None:
            context.setVelocitiesToTemperature(stage["temperature_K"], MODEL["seed"])
        else:
            context.setVelocities(velocities)
        for name, item in (("system", parts), ("integrator", integrator)):
            text = mm.XmlSerializer.serialize(item)
            (HERE / f"{stage['name']}.{name}.xml").write_text(text, encoding="utf-8")
        with (
            (HERE / f"{stage['name']}.csv").open("w", encoding="ascii") as table,
            (HERE / f"{stage['name']}.xyz").open("w", encoding="ascii") as frames,
        ):
            table.write("step,temperature_K,pressure_bar,potential,kinetic,volume_nm3\n")
            for step in range(0, stage["steps"] + 1, MODEL["stride"]):
                if step:
                    integrator.step(MODEL["stride"])
                keep = step % MODEL["frame_stride"] == 0
                state = context.getState(
                    getEnergy=True, getVelocities=True, getPositions=keep
                )
                v = state.getVelocities(asNumpy=True)._value
                v = v - (mass[:, None] * v).sum(0) / mass.sum()
                kinetic = 0.5 * float((mass[:, None] * v * v).sum())
                row = (
                    2 * kinetic / (degrees * R),
                    barostat.computeCurrentPressure(context)._value,
                    state.getPotentialEnergy()._value,
                    kinetic,
                    state.getPeriodicBoxVolume()._value,
                )
                table.write(f"{step}," + ",".join(f"{x!r}" for x in map(float, row)) + "\n")
                if keep:
                    sides = [state.getPeriodicBoxVectors()[k][k]._value for k in range(3)]
                    frames.write(f"{len(symbols)}\nstep={step} box_nm={sides}\n")
                    x = 10 * state.getPositions(asNumpy=True)._value
                    frames.writelines(
                        f"{s} {p[0]:.5f} {p[1]:.5f} {p[2]:.5f}\n"
                        for s, p in zip(symbols, x, strict=True)
                    )
        last = context.getState(getPositions=True, getVelocities=True)
        (HERE / f"{stage['name']}.state.xml").write_text(
            mm.XmlSerializer.serialize(last), encoding="utf-8"
        )
        positions, velocities = last.getPositions(), last.getVelocities()
        box = last.getPeriodicBoxVectors()
    print("OpenMM", mm.version.full_version)


if __name__ == "__main__":
    if sys.argv[1:2] == ["forces"]:
        forces(*sys.argv[2:])
    else:
        verify() if sys.argv[1:] == ["verify"] else run()
