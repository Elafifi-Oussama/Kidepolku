"""Small explicit-solvent complex startup with continuous, protein-fitted coordinates."""

from __future__ import annotations

import csv
import gzip
import json
import math
from dataclasses import replace
from hashlib import sha256
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import Any

from ._complex_system import Assembly
from ._dcd import finish_map, start_map, write_frame
from ._engine import read_openmm
from ._minimum import minimize
from ._solution_openmm import _labels
from .complex_md import ComplexRun, ComplexSample, Data
from .trajectory import AtomIdentity, Trajectory, TrajectoryFrame
from .units import K, bar, kJ_per_mol, nm, ps


def _save(path: Path, data: Data) -> None:
    path.write_text(
        json.dumps(data, allow_nan=False, separators=(",", ":")) + "\n", encoding="utf-8"
    )


def save_xml(out: Path, name: str, obj: Any) -> None:
    """Save a native OpenMM object without losing coordinate precision."""
    mm = import_module("openmm")
    (out / (name + ".xml.gz")).write_bytes(
        gzip.compress(mm.XmlSerializer.serialize(obj).encode(), mtime=0)
    )


def simulate(
    box: Assembly, out: Path, review: Data, seed: int, steps: int, every: int
) -> ComplexRun:
    """Integrate without restraints, saving the complete periodic system."""
    mm, app, np = map(import_module, ("openmm", "openmm.app", "numpy"))
    u = mm.unit
    energy = u.kilojoule_per_mole
    n = box.system.getNumParticles()
    dof = 3 * n - box.system.getNumConstraints() - 3
    integrator = mm.LangevinMiddleIntegrator(
        300 * u.kelvin, 1 / u.picosecond, 1 * u.femtosecond
    )
    integrator.setRandomNumberSeed(seed + 1)
    integrator.setConstraintTolerance(1e-6)
    cpu = mm.Platform.getPlatformByName("CPU")
    ctx = mm.Context(
        box.system, integrator, cpu, {"Threads": "1", "DeterministicForces": "true"}
    )
    ctx.setPositions(box.positions * u.nanometer)
    ctx.applyConstraints(1e-6)

    save_xml(out, "system", box.system)
    save_xml(out, "integrator", integrator)
    packed = ctx.getState(getPositions=True, getEnergy=True)
    save_xml(out, "packed", packed)
    before = packed.getPotentialEnergy().value_in_unit(energy)
    if not math.isfinite(before):
        raise ValueError("Nonfinite initial energy.")
    report = minimize(ctx, cap=500, tolerance=50 * kJ_per_mol / nm)
    if not report.passes or report.passes[-1] >= report.cap:
        raise ValueError("Final minimization pass unresolved. Review the docked geometry.")
    ctx.applyConstraints(1e-6)
    ctx.setVelocitiesToTemperature(300 * u.kelvin, seed + 2)
    speed = u.nanometer / u.picosecond
    values = (
        ctx.getState(getVelocities=True).getVelocities(asNumpy=True).value_in_unit(speed)
    )
    masses = [box.system.getParticleMass(i).value_in_unit(u.dalton) for i in range(n)]
    ctx.setVelocities((values - np.average(values, axis=0, weights=masses)) * speed)
    ctx.applyVelocityConstraints(1e-6)
    initial = ctx.getState(getPositions=True, getVelocities=True, getEnergy=True)
    after = initial.getPotentialEnergy().value_in_unit(energy)
    if not math.isfinite(after) or after >= before:
        raise ValueError("Minimization did not lower the potential energy.")
    save_xml(out, "initial", initial)
    details = dict(
        review=review,
        system=box.details,
        box_nm=box.box,
        steps=steps,
        every=every,
        timestep_fs=1,
        dof=dof,
        ion_seed=seed,
        velocity_seed=seed + 2,
        thermostat_seed=seed + 1,
        integrator="LangevinMiddle",
        friction_per_ps=1,
        platform="CPU, 1 thread",
        versions={
            pkg: version(pkg)
            for pkg in ("openmm", "openff-toolkit", "openff-interchange", "rdkit", "numpy")
        },
        packed_kJ_mol=before,
        minimized_kJ_mol=after,
        minimization=report.record(),
    )
    return collect(ctx, box, out, initial, details)


def collect(
    ctx: Any, box: Assembly, out: Path, initial: Any, details: Data, monitor: Any = None
) -> ComplexRun:
    """Record the native cell, observables and motion at the same sample times."""
    mm, app, np = map(import_module, ("openmm", "openmm.app", "numpy"))
    u = mm.unit
    energy = u.kilojoule_per_mole
    gas = u.MOLAR_GAS_CONSTANT_R.value_in_unit(energy / u.kelvin)
    steps, every, dof = details["steps"], details["every"], details["dof"]
    integrator = ctx.getIntegrator()
    stage = details.get("equilibration")
    extension = details.get("extension")
    start = extension["start_step"] if extension else 0
    first = start + every if extension else 0
    pressures = []
    cells = []
    labels = _labels(app, out / "system.pdb", box.topology, initial.getPositions())
    heavy = [
        a.index
        for a in box.topology.atoms()
        if (a.index < box.protein_count or a.index >= box.ligand_start)
        and a.element.symbol != "H"
    ]
    frames = []
    path = out / "trajectory.dcd"
    with (
        path.open("xb") as binary,
        (out / "trajectory.dcd.atoms.json").open("x", encoding="ascii") as mapping,
    ):
        dcd = app.DCDFile(
            binary, box.topology, 0.001 * u.picosecond, firstStep=first, interval=every
        )
        start_map(mapping, labels, 1.0, every, origin=first)
        for step in range(first, start + steps + 1, every):
            if step:
                if not extension and stage and step - every == stage["nvt_steps"]:
                    monitor.setFrequency(stage["frequency"])
                    save_xml(out, "system-npt", box.system)
                integrator.step(every)
            state = ctx.getState(
                getPositions=True,
                getEnergy=True,
                getVelocities=step == start + steps,
                enforcePeriodicBox=False,
            )
            xyz = state.getPositions(asNumpy=True).value_in_unit(u.nanometer)
            pe = state.getPotentialEnergy().value_in_unit(energy)
            temp = 2 * state.getKineticEnergy().value_in_unit(energy) / (dof * gas)
            stamp = state.getTime().value_in_unit(u.picosecond)
            if (
                state.getStepCount() != step
                or not math.isclose(stamp, step * 0.001, abs_tol=1e-12)
                or not math.isfinite(temp + pe)
                or temp <= 0
            ):
                raise ValueError("Invalid OpenMM time, energy or kinetic temperature.")
            cell = state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(u.nanometer)
            sides = np.diag(cell)
            if (
                not np.all(np.isfinite(cell))
                or np.any(sides <= 2)
                or not np.array_equal(cell, np.diag(sides))
            ):
                raise ValueError("Invalid orthorhombic simulation cell.")
            if stage:
                p = monitor.computeCurrentPressure(ctx).value_in_unit(u.bar)
                if not math.isfinite(p):
                    raise ValueError("Invalid instantaneous pressure.")
                pressures.append(p)
                cells.append(sides.tolist())
            write_frame(dcd, mapping, step - first, xyz, tuple(sides.tolist()))
            frames.append((step, temp, pe, xyz[heavy]))
        binary.flush()
        finish_map(path, mapping)
    save_xml(out, "final", state)
    if extension:
        (out / "restart.chk").write_bytes(ctx.createCheckpoint())
        reference = read_openmm(
            gzip.decompress((out / "reference.xml.gz").read_bytes()).decode()
        )
        points = reference.getPositions(asNumpy=True).value_in_unit(u.nanometer)
        frames.insert(0, (0, 0.0, 0.0, points[heavy]))
    samples, motion = _measure(box, heavy, labels, frames)
    if extension:
        samples.pop(0)
        motion["frames"].pop(0)
    if stage:
        motion["analysis"]["reference"] = "Continuation step 0, after the parent startup"
        for i, sample in enumerate(samples):
            phase = "NVT" if sample.step <= stage["nvt_steps"] else "NPT"
            samples[i] = replace(
                sample,
                pressure=pressures[i] * bar,
                ensemble=phase,
                volume=math.prod(cells[i]) * nm**3,
            )
            motion["frames"][i].update(
                pressure_bar=pressures[i], ensemble=phase, volume_nm3=math.prod(cells[i])
            )
        stage["cells_nm"] = cells
    _save(out / "motion.json", motion)
    with (out / "samples.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            [key for key in motion["frames"][0] if key != "points_nm"],
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(motion["frames"])
    details.update(
        analysis=motion["analysis"],
        sha256={
            str(p.relative_to(out)): sha256(p.read_bytes()).hexdigest()
            for p in sorted(out.rglob("*"))
            if p.is_file()
        },
    )
    _save(out / "complex.json.tmp", details)
    (out / "complex.json.tmp").replace(out / "complex.json")
    return ComplexRun(out, tuple(samples), details)


def _measure(
    box: Assembly,
    heavy: list[int],
    labels: list[Data],
    frames: list[tuple[int, float, float, Any]],
) -> tuple[list[ComplexSample], Data]:
    """Fit on Cα only. Always measure the same continuous copy of the complex."""
    np = import_module("numpy")
    sites = list(box.topology.atoms())
    count = sum(i < box.protein_count for i in heavy)
    ca = [
        j
        for j, i in enumerate(heavy[:count])
        if sites[i].name == "CA" and sites[i].element.symbol == "C"
    ]
    atoms = tuple(AtomIdentity(**labels[i]) for i in heavy)
    trace = Trajectory(
        atoms,
        tuple(
            TrajectoryFrame(
                k,
                step,
                step * 0.001 * ps,
                tuple((float(x) * nm, float(y) * nm, float(z) * nm) for x, y, z in xyz),
                atoms=atoms,
            )
            for k, (step, _, _, xyz) in enumerate(frames)
        ),
        {},
        "OpenMM continuous positions",
    )
    aligned = trace.align(trace.select(indices=ca))
    reference = frames[0][-1]
    samples = []
    rows = []
    nearby: set[int] = set()
    for frame, (_, temp, pe, _) in zip(aligned.frames, frames, strict=True):
        xyz = np.asarray([[a.value for a in p] for p in frame.positions])
        squared = np.sum((xyz - reference) ** 2, axis=1)
        protein = float(np.sqrt(squared[ca].mean()))
        ligand = float(np.sqrt(squared[count:].mean()))
        distances = np.linalg.norm(xyz[:count, None, :] - xyz[None, count:, :], axis=2)
        closest = float(distances.min())
        contacts = int(np.count_nonzero(distances <= 0.4))
        nearby.update(
            sites[heavy[j]].residue.index
            for j in np.flatnonzero(distances.min(axis=1) <= 0.45)
        )
        sample = ComplexSample(
            frame.step,
            frame.time,
            temp * K,
            pe * kJ_per_mol,
            protein * nm,
            ligand * nm,
            closest * nm,
            contacts,
        )
        samples.append(sample)
        rows.append(
            dict(
                step=frame.step,
                time_ps=frame.time.value,
                temperature_K=temp,
                potential_kJ_mol=pe,
                protein_rmsd_nm=protein,
                ligand_rmsd_nm=ligand,
                closest_nm=closest,
                contacts=contacts,
                points_nm=xyz,
            )
        )
    keep = [
        j for j, i in enumerate(heavy) if j >= count or sites[i].residue.index in nearby
    ]
    mapping = {heavy[j]: k for k, j in enumerate(keep)}
    links = [
        [mapping[a.index], mapping[b.index]]
        for a, b in box.topology.bonds()
        if a.index in mapping and b.index in mapping
    ]
    view = []
    for i in mapping:
        site = sites[i]
        res = site.residue
        view.append(
            dict(
                index=i,
                serial=labels[i]["serial"],
                element=site.element.symbol,
                name=site.name,
                residue=res.name,
                number=res.id,
                chain=res.chain.id,
                ligand=i >= box.ligand_start,
            )
        )
    for row in rows:
        row["points_nm"] = row["points_nm"][keep].round(6).tolist()
    analysis = dict(
        reference="Minimized step 0",
        fit="Unweighted Kabsch on protein Cα only",
        alpha_carbons=len(ca),
        ligand_heavy=len(heavy) - count,
        protein_heavy=count,
        contacts="All protein–ligand heavy atom pairs at or below 0.40 nm, continuous copy",
        view="Ligand and protein residues within 0.45 nm at any sample, heavy atoms only. Topology links omit bond order.",
    )
    return samples, dict(atoms=view, links=links, frames=rows, analysis=analysis)
