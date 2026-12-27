"""Guess how long a simulation takes on one engine, before it starts.

The numbers are processor seconds of one core of a shared virtual machine with AVX2, for
LAMMPS 22 Jul 2025, OpenMM 8.6.1 (CPU platform) and GROMACS 2026.3. They come from 36 short
runs at constant pressure: TIP3P water with 1998, 7998 and 24999 atoms and a cutoff of 0.9 nm,
7998 atoms with 1.2 nm, and 8000 argon atoms without charges. The time of one step was
proportional to the number of atoms within 20 % on every engine.

Not measured: several cores, a graphics card, other processors, constant volume. The time on
more cores assumes that the speed grows with the power 0.9 of their number. Another processor
can easily be two times faster or slower, so the forecast is good within a factor of FACTOR.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from ._setup import Setup

FACTOR = 3.0


@dataclass(frozen=True)
class Estimate:
    """A rough forecast. The real time may be FACTOR times shorter or longer."""

    engine: str
    atoms: int
    steps: int
    seconds: float
    memory_mb: float


@dataclass(frozen=True)
class _Cost:
    """Microseconds for each atom, and kB of memory for each atom."""

    pair: float  # a step, for each neighbour within the cutoff
    rest: float  # a step, for everything else
    mesh: float  # a step, for the charges beyond the cutoff
    sample: float  # one row of series.csv
    frame: float  # one structure of the trajectory, written and read again
    minimize: float  # one step of the minimization
    start: float  # reading the input
    memory: float


_COSTS = {
    "LAMMPS": _Cost(0.0177, 0.07, 1.36, 1.6, 2.7, 3.6, 40, 17),
    "OpenMM": _Cost(0.0162, 0.22, 1.41, 10.5, 4.2, 24, 63, 25),
    "GROMACS": _Cost(0.0018, 0.05, 0.22, 0.2, 1.9, 1.5, 21, 22),
}
# The independent energy and the energy of the engine before the run, for each atom. Taken
# from boxes of 16 000 to 97 000 atoms, where both together took 4 to 67 s.
_CHECK = 450.0


def estimate(setup: Setup, engine: str, cores: int | None = None) -> Estimate:
    """Forecast the whole run: check, minimization, all stages and reading the results.

    The memory is that of Kidepolku and the engine together, during the check. It is an
    upper value from boxes of 60 018 and 97 035 atoms.
    """
    cost, atoms = _COSTS[engine], setup.atoms
    f = setup.interactions
    speed = (cores or setup.cores) ** 0.9
    density = atoms / math.prod(setup.box)
    neighbours = 2 / 3 * math.pi * f.cutoff**3 * density
    step = cost.pair * neighbours + cost.rest + (cost.mesh if f.pme else 0)
    steps = sum(s.steps for s in setup.stages)
    samples = sum(s.steps // setup.stride + 1 for s in setup.stages)
    frames = sum(s.steps // setup.frame_stride + 1 for s in setup.stages)
    each = (steps * step + setup.minimize * cost.minimize) / speed
    each += samples * cost.sample + frames * cost.frame + cost.start + _CHECK
    return Estimate(
        engine, atoms, steps, 0.5 + 1e-6 * atoms * each, 60 + 1e-3 * atoms * cost.memory
    )
