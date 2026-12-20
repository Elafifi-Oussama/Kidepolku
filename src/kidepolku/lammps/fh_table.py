"""RSQ grid for LAMMPS units real. The pair formula lives in the shared core."""

import math

from ..feynman_hibbs import FeynmanHibbsLennardJones
from ..units import angstrom, nm
from .real import KJ_PER_KCAL

FILENAME = "fh2.table"
POINTS = 32769


def render(potential: FeynmanHibbsLennardJones) -> str:
    """Match the internal linear grid. Write the left limits at the outer node."""
    low = potential.inner_radius.to(angstrom).value
    high = potential.cutoff.to(angstrom).value
    lines = [
        "# UNITS: real",
        "# FH2: index  r [angstrom]  energy [kcal/mol]  radial force [kcal/(mol angstrom)]",
        f"# T = {potential.temperature}   reduced mass = {potential.reduced_mass}",
        "",
        "FH2",
        f"N {POINTS} RSQ {low:.15g} {high:.15g}",
        "",
    ]
    delta = (high**2 - low**2) / (POINTS - 1)
    for i in range(POINTS):
        r = math.sqrt(low**2 + i * delta)
        # LAMMPS excludes r >= cutoff. A zero outer force would distort the last interval.
        r_nm = potential.cutoff.to(nm).value if i == POINTS - 1 else r / 10
        energy, force = potential._inside(r_nm)
        lines.append(
            f"{i + 1} {r:.17g} {energy / KJ_PER_KCAL:.17g} {force / (10 * KJ_PER_KCAL):.17g}"
        )
    return "\n".join(lines) + "\n"
