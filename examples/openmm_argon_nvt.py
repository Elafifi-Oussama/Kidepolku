"""Inspect the 32 ps argon window and the longer 64 ps window on the same path."""

from kidepolku import (
    NVT,
    Atom,
    Box,
    K,
    LennardJones,
    OpenMM,
    Simulation,
    System,
    Thermostat,
    diagnose,
    e,
    fs,
    g_per_mol,
    nm,
    ps,
)


def argon_bath() -> Simulation:
    """Prepare a fixed-volume 216-site control with explicit temperature coupling."""
    atom = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
    return Simulation(
        system=System.from_atoms([atom] * 216, Box.cubic(2.2 * nm)).on_grid((6, 6, 6)),
        ensemble=NVT(85 * K, Thermostat(100 * fs)),
        timestep=2 * fs,
        seed=42,
        potential=LennardJones.for_substance("argon"),
    )


def main() -> None:
    """Keep the original warning visible and state exactly which samples are used."""
    study = argon_bath()
    backend = OpenMM.langevin_middle(every=25)
    print(study.check(backend))
    run = study.run(duration=64 * ps, backend=backend)
    print("Saved in", run.directory)
    # From step zero through 8 ps inclusive, 161 samples at 50 fs intervals.
    first = diagnose(
        [row.temperature for row in run.thermo[:641]], interval=50 * fs, discard=161
    )
    extended = run.diagnose("temperature", discard=161)
    for end, diagnostic in [(32, first), (64, extended)]:
        print(f"8 < t <= {end} ps", diagnostic.mean)
        print("Half means", diagnostic.first_half.mean, diagnostic.second_half.mean)
        print("Corrected SEM", diagnostic.uncertainty or "withheld")
        for warning in diagnostic.warnings:
            print(warning)
    print("These kinetic diagnostics cannot establish equilibration.")


if __name__ == "__main__":
    main()
