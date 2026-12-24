"""Periodic Cα warmup springs and per-frame isolated protein observables."""

from __future__ import annotations

from typing import Any

from ._complex_stability import _screen
from ._rmsd import cartesian_rmsd
from .academic import Result
from .trajectory import AtomIdentity, Trajectory, TrajectoryFrame
from .units import Unit, fs, nm, ps


def ca_springs(mm: Any, indices: list[int], positions: Any, spring: float) -> Any:
    """Restrain only the selected Cα positions until the end of NVT."""
    force = mm.CustomExternalForce("0.5*k_ca*periodicdistance(x,y,z,x0,y0,z0)^2")
    force.setName("C-alpha warmup restraint")
    force.addGlobalParameter("k_ca", spring)
    force.setForceGroup(31)
    for name in ("x0", "y0", "z0"):
        force.addPerParticleParameter(name)
    for i in indices:
        force.addParticle(i, positions[i].value_in_unit(mm.unit.nanometer))
    return force


def ca_positions(context: Any, indices: list[int], u: Any) -> Any:
    """Keep the original whole protein copy before solvent wrapping for DCD."""
    obs = context.getState(getPositions=True, enforcePeriodicBox=False)
    return obs.getPositions(asNumpy=True).value_in_unit(u.nanometer)[indices, :]


def measure(
    topology: Any,
    review: dict[str, Any],
    rows: list[tuple[float, ...]],
    names: tuple[str, ...],
    units: tuple[Unit, ...],
    volumes: list[float],
    ca_frames: list[Any],
    bias: float | None,
    *,
    start_step: int | None = None,
) -> tuple[list[Result], dict[str, Any]]:
    """Use every NPT observation, keeping the minimized reference out of the series."""
    sites = list(topology.atoms())
    atoms = tuple(
        AtomIdentity(
            int(a.id),
            a.name,
            a.element.symbol,
            a.residue.chain.id,
            int(a.residue.id),
            a.residue.name,
        )
        for a in (sites[i] for i in review["ca_indices"])
    )
    start = review["nvt_steps"] if start_step is None else start_step
    steps = [start + 5 * i for i in range(1, len(rows) + 1)]
    dt = review["timestep_fs"] * fs
    frames = tuple(
        TrajectoryFrame(
            i,
            step,
            (step * dt).to(ps),
            tuple((float(x) * nm, float(y) * nm, float(z) * nm) for x, y, z in points),
            atoms=atoms,
        )
        for i, (step, points) in enumerate(zip([0, *steps], ca_frames, strict=True))
    )
    trace = Trajectory(atoms, frames, {}, "OpenMM whole coordinates")
    # The minimized reference precedes warmup. It is not a uniformly sampled NPT point.
    selection = trace.select(atom_name="CA")
    rmsd = cartesian_rmsd(trace.align(selection, reference=0), selection, 0)[1:]
    metrics = {}
    results = []
    for i, (name, unit) in enumerate(zip(names, units, strict=True)):
        target = {"Temperature": review["target_K"], "Pressure": review["target_bar"]}.get(
            name
        )
        entry = _screen([row[i] * unit for row in rows], 5 * dt, target)
        metrics[name.lower().replace(" ", "_")] = entry
        note = "All NPT samples. " + (
            " ".join(entry["warnings"]) or "Correlation-corrected SEM."
        )
        sem = entry["sem"] * unit if entry["sem"] is not None else None
        results.append(Result(name, entry["mean"] * unit, sem, note))
    metrics["volume"] = _screen([v * nm**3 for v in volumes], 5 * dt)
    metrics["ca_rmsd"] = _screen(list(rmsd), 5 * dt)
    return results, dict(
        steps=steps,
        times_ps=[f.time.value for f in frames[1:]],
        metrics=metrics,
        nvt_final_restraint_kJ_mol=bias,
        npt_spring_kJ_mol_nm2=0,
        reference="Uniform Kabsch fit of protein Cα sites to the minimized structure, before NVT.",
        limits=review["limits"],
    )
