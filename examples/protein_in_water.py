"""Small reviewed 1UBQ protocol. Install the openmm extra and cache the PDB first."""

from kidepolku import NPT, TIP3P, Amber14, K, OpenMM, ProteinSimulation, bar, fs
from kidepolku.bio import Protein


def main() -> None:
    """Retain the partial-occupancy tail, remove crystal waters and use pH 7."""
    structure = Protein.from_rcsb("1UBQ", offline=True)
    print(structure.inspect())
    simulation = ProteinSimulation(
        protein=structure,
        force_field=Amber14(),
        water=TIP3P(),
        ensemble=NPT(temperature=300 * K, pressure=1 * bar),
        timestep=2 * fs,
        seed=42,
        nvt_steps=100,
        reviewed=True,
    )
    print(simulation.check())
    run = simulation.run(steps=350, backend=OpenMM())
    for result in run.results:
        print(result)
    print(run.trajectory)
    print("Short protocol check only. No equilibrium inference.")


if __name__ == "__main__":
    main()
