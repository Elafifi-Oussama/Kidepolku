"""Check 1,000 water molecules and document a plan without launching a job."""

from pathlib import Path

from kidepolku import (
    NVT,
    Box,
    Citation,
    Experiment,
    K,
    Molecule,
    Result,
    Simulation,
    Slurm,
    System,
    e,
    fs,
    nm,
)

# Plain XYZ carries geometry only. Assign model charges explicitly in O, H, H order.
water = Molecule.from_file(Path(__file__).with_name("water.xyz"))
if [a.symbol for a in water.atoms] != ["O", "H", "H"]:
    raise ValueError("The water template needs atoms in O, H, H order for these charges.")
water = water.with_charges([-0.8476 * e, 0.4238 * e, 0.4238 * e])

# Each copy initially has the same coordinates. Place distinct anchors for this test.
system = System(molecules=[water] * 1000, box=Box.cubic(3.1 * nm)).on_grid((10, 10, 10))
simulation = Simulation(
    system=system, ensemble=NVT(temperature=300 * K), timestep=1 * fs, seed=42
)
experiment = Experiment(
    question="What number density does the specified water box impose?",
    hypothesis="The nominal number density lies between 33 and 34 molecules per cubic nanometre.",
    simulation=simulation,
    seed=42,
)
info = system.inspect()
density = Result(
    "Nominal molecular number density",
    info.density,
    uncertainty=0 * info.density.unit,
    uncertainty_note="N/V for fixed input values only. No sampling or physical uncertainty was estimated.",
)
experiment.add_result(density)
experiment.add_claim(
    f"The specified box gives {info.density.value:.3f} molecules per cubic nanometre.",
    evidence=[density],
)
experiment.add_citation(
    Citation(
        "10.1021/j100308a038",
        "Berendsen, Grigera and Straatsma (1987). The missing term in effective pair potentials.",
    )
)


def main() -> None:
    """Print checks and save the draft, provenance record and batch template."""
    print(info)
    report = experiment.check()  # Includes simulation.check().
    print(report)
    if not report.ok:
        raise SystemExit(1)
    plan = simulation.run(steps=100_000, backend=Slurm(nodes=4, time="02:00:00"))
    draft = experiment.to_paper_draft()
    output = Path("water-output")
    output.mkdir(exist_ok=True)
    (output / "draft.md").write_text(draft, encoding="utf-8", newline="\n")
    experiment.export_provenance(output / "provenance.json", plan)
    plan.write_script(output / "water.sbatch")
    print(draft)
    print(plan.script)
    print(
        "Saved water-output/. Dry run only. No trajectory was calculated and no job was submitted."
    )


if __name__ == "__main__":
    main()
