"""Review whether the chosen engine adapter can render this ensemble."""

from kidepolku import (
    NPT,
    Atom,
    Box,
    K,
    LennardJones,
    Simulation,
    System,
    bar,
    e,
    fs,
    g_per_mol,
    kJ_per_mol,
    nm,
)
from kidepolku.lammps.inputs import render_inputs

atom = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
system = System.from_atoms([atom] * 8, box=Box.cubic(2 * nm)).on_grid((2, 2, 2))
simulation = Simulation(
    system,
    NPT(85 * K, 1 * bar),
    2 * fs,
    seed=42,
    potential=LennardJones(0.996 * kJ_per_mol, 0.3405 * nm, 0.85125 * nm),
)
try:
    render_inputs(simulation, steps=100)
except ValueError as problem:
    raise SystemExit(f"[ERROR] {problem}") from None
