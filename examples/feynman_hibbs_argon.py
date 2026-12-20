"""Paired classical and FH2 NVT runs with a fixed box and a shared seed per pair."""

import math
import statistics
from dataclasses import replace

from kidepolku import (
    LAMMPS,
    NVT,
    Atom,
    Box,
    FeynmanHibbsLennardJones,
    K,
    LennardJones,
    Result,
    Simulation,
    System,
    Unit,
    bar,
    e,
    fs,
    g_per_mol,
    kJ_per_mol,
    nm,
)

SEEDS = (42, 137, 281, 503, 761, 997)


def estimate(label: str, values: list[float], unit: Unit) -> Result:
    """Across-seed standard error of one run mean or difference per seed."""
    return Result(
        label,
        statistics.fmean(values) * unit,
        statistics.stdev(values) / math.sqrt(len(values)) * unit,
        f"SE across {len(values)} seed pairs. Equilibration unverified.",
    )


def main() -> None:
    """Retain every run directory and calculate the paired difference before its SE."""
    atom = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
    system = System.from_atoms([atom] * 216, Box.cubic(2.2 * nm)).on_grid((6, 6, 6))
    lj = LennardJones.for_substance("argon")
    fh = FeynmanHibbsLennardJones.for_substance("argon", temperature=85 * K, order=2)
    print(fh.parameters, fh.source)
    backend = LAMMPS()
    pairs = []
    for seed in SEEDS:
        simulation = Simulation(system, NVT(85 * K), 2 * fs, seed, lj)
        corrected = replace(simulation, potential=fh)
        for study in (simulation, corrected):
            report = study.check(backend)
            if report.status != "ok":
                raise ValueError(str(report))
        classical = simulation.run(steps=20_000, backend=backend)
        fh_run = corrected.run(steps=20_000, backend=backend)
        print(seed, classical.directory, fh_run.directory)
        pairs.append((classical.results, fh_run.results))
    for i, unit in enumerate((K, bar, kJ_per_mol, kJ_per_mol, kJ_per_mol)):
        name = pairs[0][0][i].name
        first = [a[i].value.to(unit).value for a, b in pairs]
        second = [b[i].value.to(unit).value for a, b in pairs]
        delta = [y - x for x, y in zip(first, second, strict=True)]
        print(estimate("LJ " + name, first, unit))
        print(estimate("FH2 " + name, second, unit))
        print(estimate("FH2 minus LJ " + name, delta, unit))
    print(
        "Mechanical energy per mole of boxes. This comparison cannot establish equilibrium."
    )


if __name__ == "__main__":
    main()
