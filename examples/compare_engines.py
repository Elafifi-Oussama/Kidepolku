"""One physical specification and matched sampling across three local engines."""

from kidepolku import (
    GROMACS,
    LAMMPS,
    NVE,
    Atom,
    Box,
    K,
    LennardJones,
    OpenMM,
    Simulation,
    System,
    e,
    fs,
    g_per_mol,
    nm,
)


def argon() -> Simulation:
    """Prepare a neutral, fixed-volume argon cell with one shared velocity draw."""
    atom = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
    return Simulation(
        system=System.from_atoms([atom] * 216, Box.cubic(2.2 * nm)).on_grid((6, 6, 6)),
        ensemble=NVE(initial_temperature=85 * K, shared_velocities=True),
        timestep=1 * fs,
        seed=42,
        potential=LennardJones.for_substance("argon"),
    )


def main() -> None:
    """Print five estimates per engine with the same sampling and block settings."""
    simulation = argon()
    backends: tuple[LAMMPS | OpenMM | GROMACS, ...] = (
        LAMMPS(thermo_every=1, dump_every=1, block_size=10),
        OpenMM(),
        GROMACS(),
    )
    for backend in backends:
        print(type(backend).__name__, simulation.check(backend))
        run = simulation.run(steps=100, backend=backend)
        print(run.directory)
        for result in run.results:
            print(result)


if __name__ == "__main__":
    main()
