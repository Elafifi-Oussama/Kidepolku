"""Run a small argon-like LJ benchmark locally or just prepare its inputs."""

import argparse
from pathlib import Path

from kidepolku import (
    LAMMPS,
    NVE,
    NVT,
    Atom,
    Box,
    Experiment,
    K,
    LAMMPSRun,
    LennardJones,
    Simulation,
    System,
    e,
    fs,
    g_per_mol,
    kJ_per_mol,
    nm,
)


def argon_simulation(ensemble: str = "NVT") -> Simulation:
    """Place 216 neutral sites on a simple cubic grid. This is a starting geometry."""
    argon = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
    system = System.from_atoms([argon] * 216, box=Box.cubic(2.2 * nm)).on_grid((6, 6, 6))
    return Simulation(
        system=system,
        ensemble=NVT(85 * K) if ensemble == "NVT" else NVE(initial_temperature=85 * K),
        timestep=2 * fs,
        seed=42,
        potential=LennardJones(
            epsilon=0.996 * kJ_per_mol,
            sigma=0.3405 * nm,
            cutoff=2.5 * 0.3405 * nm,
            shift=True,
        ),
    )


def document(run: LAMMPSRun) -> None:
    """Connect only measured quantities to evidence and keep incomplete drafts labeled."""
    sim = run.plan.simulation
    experiment = Experiment(
        question="What averages are observed in this finite, fixed-volume LJ run?",
        hypothesis="The mean temperature remains near the initial 85 K.",
        simulation=sim,
        run=run,
    )
    for result in run.results:
        experiment.add_result(result)
        print(result)
    if run.temperature.uncertainty is not None:
        experiment.add_claim(
            f"The sampled mean temperature was {run.temperature.value}.",
            evidence=[run.temperature],
        )
    if run.pressure.uncertainty is not None:
        experiment.add_claim(
            f"The sampled mean pressure was {run.pressure.value}.", evidence=[run.pressure]
        )
    if run.total_energy.uncertainty is not None:
        experiment.add_claim(
            f"The sampled mean cell energy was {run.total_energy.value}.",
            evidence=[run.total_energy],
        )
    (run.directory / "draft.md").write_text(
        experiment.to_paper_draft(), encoding="utf-8", newline="\n"
    )
    if experiment.check().ok:
        experiment.export_provenance(run.directory / "study.json", run)
    else:
        print("Incomplete evidence. See draft.md for review. No study.json was exported.")


def main() -> None:
    """Prepare or run one local study and print the location of all raw files."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="only write the two input files and provenance",
    )
    parser.add_argument("--executable", default="lmp")
    parser.add_argument("--ensemble", choices=["NVT", "NVE"], default="NVT")
    parser.add_argument("--steps", type=int, default=20000)
    parser.add_argument(
        "--output", type=Path, help="new or empty directory (default: a fresh directory)"
    )
    parser.add_argument(
        "--vectors",
        action="store_true",
        help="dump velocities and forces as well as positions",
    )
    parser.add_argument(
        "--images",
        action="store_true",
        help="save ix iy iz for no-jump trajectory analysis",
    )
    parser.add_argument(
        "--dump-every", type=int, default=500, help="steps between saved frames"
    )
    args = parser.parse_args()
    sim = argon_simulation(args.ensemble)
    backend = LAMMPS(
        executable=args.executable,
        directory=args.output,
        velocities=args.vectors,
        forces=args.vectors,
        image_flags=args.images,
        dump_every=args.dump_every,
    )
    print(sim.check())
    try:
        if args.dry_run:
            plan = backend.prepare(sim, args.steps)
            print(f"Dry run only. Input files in {plan.directory}")
            return
        run = sim.run(steps=args.steps, backend=backend)
    except (ValueError, OSError, RuntimeError) as exc:
        parser.exit(1, f"{exc}\n")
    print(f"{run.engine_version} | {args.ensemble} | {args.steps} steps | {run.directory}")
    print(f"{len(run.thermo)} thermo rows, {len(run.trajectory)} frames")
    document(run)
    if args.ensemble == "NVE":
        first = run.thermo[0].total_energy
        last = run.thermo[-1].total_energy
        peak = max(abs(row.total_energy - first) for row in run.thermo)
        print(f"E(0) = {first}, E(final) = {last}")
        print(f"Final minus initial = {last - first}, max sampled |E(t)-E(0)| = {peak}")
        if first.value != 0:
            print(f"Signed change / |E(0)| = {(last - first).value / abs(first.value):.8g}")
    print("Passing checks does not prove equilibration or model validity.")


if __name__ == "__main__":
    main()
