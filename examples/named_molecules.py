"""One name, one seeded geometry and one result interface for three engines."""

from kidepolku import GROMACS, LAMMPS, OpenMM, Substance


def main() -> None:
    """Compare native single-point energies. Run from an empty working directory."""
    study = Substance("ethanol").single_point(seed=42)
    print(study.parameters)
    for engine in (OpenMM(), LAMMPS(), GROMACS()):
        result = study.run(backend=engine)
        print(type(engine).__name__, result.energy, result.forces[0], result.directory)


if __name__ == "__main__":
    main()
