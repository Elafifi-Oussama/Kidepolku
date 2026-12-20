"""Independent, fixed-density neon pressure studies. All lengths in the packer are Å."""

from __future__ import annotations

import json
import math
import random
import re
import statistics
import warnings
from collections import defaultdict
from dataclasses import dataclass, replace
from itertools import product
from pathlib import Path

from .ensembles import NVT, Thermostat
from .lammps.runner import LAMMPS, LAMMPSRun
from .molecule import Atom, magnitude
from .neon import NeonHellmann2021
from .simulation import Simulation
from .system import Box, System
from .units import K, MPa, Quantity, angstrom, e, fs, g_per_cm3, g_per_mol, ps

# Campaign conversion in docs/NEON_BENCHMARK_AUDIT.md.
MASS_VOLUME = 1.66053906660
TEMPERATURE = 30.26 * K


def _pack(count: int, side: float, seed: int) -> list[list[float]]:
    """Remove overlaps from uniform random points without a crystalline template."""
    rng = random.Random(seed)
    xyz = [[rng.random() * side for _ in range(3)] for _ in range(count)]
    target = 2.96
    n = int(side / target)
    offsets = list(product((-1, 0, 1), repeat=3))
    neighbors = [
        [(i + a) % n * n * n + (j + b) % n * n + (k + c) % n for a, b, c in offsets]
        for i, j, k in product(range(n), repeat=3)
    ]
    for _ in range(160):
        bins: dict[int, list[list[float]]] = defaultdict(list)
        closest = side
        for p in xyz:
            ix, iy, iz = (int(x * n / side) % n for x in p)
            index = (ix * n + iy) * n + iz
            for key in neighbors[index]:
                for q in bins.get(key, []):
                    x = math.remainder(p[0] - q[0], side)
                    y = math.remainder(p[1] - q[1], side)
                    z = math.remainder(p[2] - q[2], side)
                    r2 = x * x + y * y + z * z
                    if r2 < target * target:
                        r = math.sqrt(r2)
                        closest = min(closest, r)
                        factor = 0.55 * (target - r) / r
                        for axis, d in enumerate((x, y, z)):
                            p[axis] = (p[axis] + factor * d) % side
                            q[axis] = (q[axis] - factor * d) % side
            bins[index].append(p)
        if closest >= 2.95:
            return xyz
    raise ValueError("Disordered neon packing did not converge. Check the density.")


@dataclass(frozen=True)
class NeonLiquid:
    """An independent liquid candidate. Equilibration and phase require verification."""

    density: Quantity
    seed: int
    atoms: int = 4000
    three_body: bool = False

    @property
    def side(self) -> Quantity:
        """Return the cubic side from the requested mass density."""
        rho = magnitude(self.density, g_per_cm3, "density")
        if not 1.18 <= rho <= 1.28:
            raise ValueError("Use a neon density in the studied range 1.18–1.28 g/cm³.")
        if type(self.atoms) is not int or self.atoms < 2:
            raise ValueError("Use an integer atom count.")
        volume = self.atoms * NeonHellmann2021.mass.to(g_per_mol).value * MASS_VOLUME / rho
        return math.pow(volume, 1 / 3) * angstrom

    def simulation(self) -> Simulation:
        """Generate a disordered start and a 30.26 K NVT simulation sampled every 50 fs."""
        if type(self.seed) is not int or not 1 <= self.seed <= 900000000:
            raise ValueError("Choose an integer seed from 1 through 900000000.")
        model = NeonHellmann2021.feynman_hibbs(
            temperature=TEMPERATURE, three_body=self.three_body
        )
        side = self.side
        if side.value <= (40 if self.three_body else 30):
            raise ValueError("Increase atom count to keep the cutoff below half the box.")
        atoms = [
            Atom("Ne", (x * angstrom, y * angstrom, z * angstrom), 0 * e, model.mass)
            for x, y, z in _pack(self.atoms, side.value, self.seed)
        ]
        system = System.from_atoms(atoms, Box.cubic(side))
        return Simulation(
            system, NVT(TEMPERATURE, Thermostat(100 * fs)), 0.5 * fs, self.seed, model
        ).sample_stress(every=100)

    def measure_pressure(
        self,
        *,
        backend: LAMMPS,
        equilibration: Quantity = 50 * ps,
        window: Quantity = 50 * ps,
        block_samples: int = 100,
    ) -> PressureMeasurement:
        """Run one continuous NVT trajectory. Durations are the discarded and measured parts."""
        if not isinstance(backend, LAMMPS):
            raise ValueError("Independent neon pressure measurements require LAMMPS.")
        first = _steps(equilibration)
        last = first + _steps(window)
        if type(block_samples) is not int or block_samples < 2:
            raise ValueError("Each block needs at least two samples.")
        controls = replace(
            backend,
            monitor_minimum=True,
            thermo_every=100,
            dump_every=last,
            velocities=True,
            equilibration_fraction=first / last,
            block_size=block_samples,
        )
        run = self.simulation().run(last, controls)
        return _measure(run, self, first, block_samples)


def _steps(duration: Quantity) -> int:
    intervals = magnitude(duration, fs, "NVT duration") / 50
    if round(intervals) < 1 or not math.isclose(
        intervals, round(intervals), rel_tol=0, abs_tol=1e-10
    ):
        raise ValueError("Use a positive multiple of 50 fs.")
    return round(intervals) * 100


def _minimum(path: Path, steps: int) -> float:
    """Check that the guard's distance stream includes the complete trajectory."""
    minimum = math.inf
    with path.open(encoding="ascii") as stream:
        if (
            stream.readline().strip() != "# Time-averaged data for fix nearest"
            or stream.readline().split() != ["#", "TimeStep", "c_closest"]
        ):
            raise ValueError("Unexpected minimum distance header.")
        for step in range(steps + 1):
            values = stream.readline().split()
            if len(values) != 2 or values[0] != str(step):
                raise ValueError(f"Missing minimum distance at step {step}.")
            value = float(values[1])
            if (
                not math.isfinite(value)
                or not NeonHellmann2021.dynamics_minimum.value <= value < 15
            ):
                raise ValueError(f"Invalid minimum distance at step {step}.")
            minimum = min(minimum, value)
        if stream.read().strip():
            raise ValueError("Unexpected extra minimum distance rows.")
    return minimum


def _estimate(values: list[float], size: int) -> tuple[float, float | None, int]:
    """Include both endpoints in the mean. Use complete blocks after the left endpoint for SE."""
    n = (len(values) - 1) // size
    error = None
    if n >= 5 and n * size >= 50:
        blocks = [
            statistics.fmean(values[1 + i * size : 1 + (i + 1) * size]) for i in range(n)
        ]
        se = statistics.stdev(blocks) / math.sqrt(n)
        if se > 0:
            error = se
    if error is None:
        warnings.warn(
            "Unresolved pressure uncertainty. Need at least 5 varying blocks and 50 samples.",
            RuntimeWarning,
            stacklevel=2,
        )
    return statistics.fmean(values), error, n


@dataclass(frozen=True)
class PressureMeasurement:
    """One trajectory with an inclusive pressure window and within-run block SE."""

    pressure: Quantity
    standard_error: Quantity | None
    temperature: Quantity
    density: Quantity
    minimum_distance: Quantity
    samples: int
    blocks: int
    run: LAMMPSRun


def _measure(
    run: LAMMPSRun, state: NeonLiquid, first: int, block_samples: int
) -> PressureMeasurement:
    last = run.plan.steps
    if not re.search(
        r"^Dangerous builds\s*=\s*0\s*$", (run.directory / "screen.txt").read_text(), re.M
    ):
        raise ValueError("Require zero dangerous neighbor builds. Inspect screen.txt.")
    minimum = _minimum(run.directory / "minimum.dat", last)
    for frame in run.trajectory:
        volume = math.prod((hi - lo).to(angstrom).value for lo, hi in frame.bounds)
        density = (
            len(frame.positions)
            * NeonHellmann2021.mass.to(g_per_mol).value
            * MASS_VOLUME
            / volume
        )
        if not math.isclose(density, state.density.to(g_per_cm3).value, rel_tol=1e-10):
            raise ValueError("Trajectory density differs from the requested state.")
    rows = [row for row in run.stress if row.step >= first]
    if [row.step for row in rows] != list(range(first, last + 1, 100)):
        raise ValueError("Pressure window must include both endpoints at 50 fs intervals.")
    values = [row.total.pressure.to(MPa).value for row in rows]
    mean, error, n = _estimate(values, block_samples)
    temp = statistics.fmean(row.temperature.to(K).value for row in rows)
    meta = dict(
        protocol="independent neon NVT",
        model="M3" if state.three_body else "M1",
        initialization="uniform random coordinates with periodic overlap relaxation to 2.96 angstrom target",
        atoms=state.atoms,
        position_and_velocity_seed=state.seed,
        density_g_cm3=density,
        side_angstrom=state.side.value,
        temperature_K=temp,
        first_step=first,
        last_step=last,
        stride_fs=50,
        samples=len(rows),
        pressure_MPa=mean,
        block_se_MPa=error,
        block_samples=block_samples,
        blocks=n,
        block_tail=(len(rows) - 1) % block_samples,
        method="trace / 3, inclusive mean, complete non-overlapping blocks after left endpoint for SE, independence unverified",
        minimum_angstrom=minimum,
        dangerous_builds=0,
        files_sha256=run.hashes,
    )
    (run.directory / "pressure.json").write_text(
        json.dumps(meta, sort_keys=True, indent=2, allow_nan=False) + "\n"
    )
    return PressureMeasurement(
        mean * MPa,
        None if error is None else error * MPa,
        temp * K,
        density * g_per_cm3,
        minimum * angstrom,
        len(rows),
        n,
        run,
    )
