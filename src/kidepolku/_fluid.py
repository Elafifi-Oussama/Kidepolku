"""One truncated and shifted Lennard-Jones fluid, written for three engines.

LAMMPS, OpenMM and GROMACS receive the same positions, velocities, cutoff and clock.
Observables are saved at a stride and returned as plain arrays, so a long run costs
eight bytes per value. Units here are nm, ps, K, MPa, g/mol and kJ/mol of cells.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import shutil
import struct
import subprocess
from array import array
from collections.abc import Iterator, Sequence
from dataclasses import asdict, dataclass, field
from importlib import import_module
from pathlib import Path
from threading import Event
from typing import Any, Literal

from ._engine import native_error, record
from ._portable import R, Vector, shared_velocities

Ensemble = Literal["NVE", "NVT", "NPT"]
# One kJ/(mol nm^3) in MPa and one MPa in atm, from exact SI constants.
_MPA = 1e27 * 1e3 / 6.02214076e23 / 1e6
_ATM = 0.101325
_KCAL = 4.184
_COLUMNS = ("step", "time_ps", "temperature_K", "pressure_MPa", "potential_kJ_mol")
_MORE = ("kinetic_kJ_mol", "volume_nm3", "density_g_cm3")
MAX_ATOMS = 99_999


@dataclass(frozen=True)
class Table:
    """A pair potential as a LAMMPS table in units real, with the text that names it."""

    name: str
    section: str
    points: int
    text: str = field(repr=False)
    model: str

    def record(self) -> dict[str, Any]:
        """Identify the table by its digest. The file itself lies beside the run."""
        digest = hashlib.sha256(self.text.encode()).hexdigest()
        return dict(name=self.name, points=self.points, sha256=digest, model=self.model)


@dataclass(frozen=True)
class Fluid:
    """A complete physical request, already converted to engine-neutral numbers."""

    symbol: str
    mass: float
    epsilon: float
    sigma: float
    cutoff: float
    positions: tuple[Vector, ...] = field(repr=False)
    side: float
    ensemble: Ensemble
    temperature: float
    pressure: float | None
    timestep: float
    steps: int
    seed: int
    stride: int = 10
    frame_stride: int = 1000
    thermostat_time: float = 0.1
    barostat_time: float = 2.0
    cores: int = 1
    table: Table | None = None
    melt: tuple[float, int] | None = None  # a higher temperature and the steps spent there
    speeds: bool = False  # save the velocities with the frames, for Green-Kubo

    def __post_init__(self) -> None:
        n = len(self.positions)
        if not 2 <= n <= MAX_ATOMS:
            raise ValueError(f"Use 2 to {MAX_ATOMS} atoms.")
        if self.steps < 1 or self.steps % self.stride or self.frame_stride % self.stride:
            raise ValueError("Steps and frames must be whole multiples of the stride.")
        if 2 * self.cutoff >= self.side:
            raise ValueError(
                f"The {self.cutoff:.4g} nm cutoff needs a box side above "
                f"{2 * self.cutoff:.4g} nm, but it is {self.side:.4g} nm. Use more atoms."
            )
        if (self.ensemble == "NPT") != (self.pressure is not None):
            raise ValueError("NPT needs a pressure. NVE and NVT take none.")
        if self.melt and (self.ensemble == "NVE" or self.melt[0] <= self.temperature):
            raise ValueError(
                "Melting needs a thermostat and a temperature above the study."
            )
        if type(self.seed) is not int or not 1 <= self.seed <= 900_000_000:
            raise ValueError("Use a seed from 1 to 900000000.")
        if type(self.cores) is not int or not 1 <= self.cores <= 1024:
            raise ValueError("Use 1 to 1024 cores.")

    @property
    def degrees(self) -> int:
        """Kinetic modes after removing the motion of the centre of mass."""
        return 3 * len(self.positions) - 3

    def velocities(self) -> tuple[Vector, ...]:
        """Return the same seeded draw for every engine, in nm/ps."""
        start = self.melt[0] if self.melt else self.temperature
        return shared_velocities(len(self.positions), self.mass, start, self.seed)

    def density(self, volume: float) -> float:
        """Convert a cell volume in nm^3 to g/cm^3."""
        return len(self.positions) * self.mass / 6.02214076e23 / volume * 1e21

    def record(self) -> dict[str, Any]:
        """Describe the request without repeating every coordinate."""
        data = asdict(self)
        data["atoms"] = len(self.positions)
        del data["positions"], data["table"]
        if self.table:
            data["table"] = self.table.record()
        return data

    @property
    def model(self) -> str:
        """Say which interaction the engine receives."""
        if self.table:
            return self.table.model
        return "12-6 Lennard-Jones, truncated and energy-shifted, no tail correction"


@dataclass(frozen=True)
class Series:
    """Equal-length columns sampled every stride, including step zero."""

    step: array[int]
    temperature: array[float]
    pressure: array[float]
    potential: array[float]
    kinetic: array[float]
    volume: array[float]

    @classmethod
    def empty(cls) -> Series:
        """Start without samples."""
        return cls(array("q"), *(array("d") for _ in range(5)))

    def add(self, step: int, *values: float) -> None:
        """Append one finite row in column order."""
        if len(values) != 5 or not all(map(math.isfinite, values)):
            raise ValueError(f"The engine reported a nonfinite value at step {step}.")
        self.step.append(step)
        for column, value in zip(
            (self.temperature, self.pressure, self.potential, self.kinetic, self.volume),
            values,
            strict=True,
        ):
            column.append(value)


@dataclass(frozen=True)
class FluidRun:
    """Checked output of one engine with a trajectory that common viewers can open."""

    engine: str
    version: str
    directory: Path
    fluid: Fluid
    series: Series
    integrator: str


def _check(fluid: Fluid, series: Series) -> None:
    """Require every sample, the engine's own temperature and a cell above twice rc."""
    expected = range(0, fluid.steps + 1, fluid.stride)
    if len(series.step) != len(expected) or any(
        a != b for a, b in zip(series.step, expected, strict=True)
    ):
        raise ValueError("The engine did not report every requested sample.")
    factor = 2 / (fluid.degrees * R)
    for step, t, k in zip(series.step, series.temperature, series.kinetic, strict=True):
        if abs(factor * k - t) > 1e-4 * max(1.0, t):
            raise ValueError(
                f"Temperature and kinetic energy disagree at step {step}. "
                "Check the degrees of freedom."
            )
    # OpenMM can finish after the atoms have flown apart, with a temperature of 1e32 K.
    unstable = "The run became unstable{}. Use a smaller timestep or check the start."
    hot = next(
        (i for i, t in enumerate(series.temperature) if t > 100 * fluid.temperature), None
    )
    if hot is not None:
        raise ValueError(unstable.format(f" at step {series.step[hot]}"))
    if fluid.ensemble == "NVE":
        start = series.potential[0] + series.kinetic[0]
        change = max(
            abs(u + k - start)
            for u, k in zip(series.potential, series.kinetic, strict=True)
        )
        if change > 0.05 * fluid.degrees * R * fluid.temperature / 2:
            raise ValueError(
                unstable.format(f". Its total energy changed by {change:.3g} kJ/mol")
            )
    smallest = min(series.volume) ** (1 / 3)
    if smallest <= 2 * fluid.cutoff:
        raise ValueError(
            f"The box shrank to {smallest:.4g} nm, not above twice the cutoff. Use more atoms."
        )


def _finish(run: FluidRun, command: list[list[str]]) -> FluidRun:
    fluid, series = run.fluid, run.series
    _check(fluid, series)
    with (run.directory / "series.csv").open("x", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow((*_COLUMNS, *_MORE))
        for i, step in enumerate(series.step):
            v = series.volume[i]
            writer.writerow(
                (
                    step,
                    round(step * fluid.timestep, 9),
                    series.temperature[i],
                    series.pressure[i],
                    series.potential[i],
                    series.kinetic[i],
                    v,
                    fluid.density(v),
                )
            )
    record(
        run.directory,
        dict(
            engine=run.engine,
            version=run.version,
            integrator=run.integrator,
            commands=command,
            request=fluid.record(),
            degrees_of_freedom=fluid.degrees,
            initial_velocities="Gaussian, zero momentum, scaled to the "
            + ("melting" if fluid.melt else "target")
            + " temperature",
            model=fluid.model,
            trajectory="trajectory.xyz, extended XYZ in angstrom, wrapped",
        ),
        (),
    )
    return run


def _frame(out: Any, fluid: Fluid, step: int, side: float, rows: Iterator[Any]) -> None:
    """Append one wrapped extended XYZ frame in angstrom."""
    a = 10 * side
    out.write(
        f"{len(fluid.positions)}\n"
        f'Lattice="{a:.6f} 0 0 0 {a:.6f} 0 0 0 {a:.6f}" Properties=species:S:1:pos:R:3 '
        f'pbc="T T T" step={step} time_ps={step * fluid.timestep:.6g}\n'
    )
    for x, y, z in rows:
        out.write(
            f"{fluid.symbol} {10 * (x % side):.5f} {10 * (y % side):.5f} "
            f"{10 * (z % side):.5f}\n"
        )


def radial(path: Path, first_step: int, *, bins: int = 100) -> list[tuple[float, float]]:
    """Average g(r) over the saved frames from first_step on, up to half the box in nm.

    Each frame is normalised by its own ideal gas, so a changing volume is handled.
    """
    np = import_module("numpy")
    counts = np.zeros(bins)
    limit = 0.0
    used = 0
    frames = []
    with path.open(encoding="ascii") as lines:
        for head in lines:
            count = int(head)
            info = next(lines)
            side = float(info.split('"')[1].split()[0]) / 10
            step = int(re.search(r" step=(\d+)", info)[1])  # type: ignore[index]
            rows = [next(lines) for _ in range(count)]
            if step >= first_step:
                frames.append((side, [r.split()[1:] for r in rows]))
    if not frames:
        return []
    count = len(frames[0][1])
    # Large systems need fewer frames for the same statistics.
    every = max(1, len(frames) * count * count // 400_000_000 + 1)
    limit = min(side for side, _ in frames) / 2
    for side, raw in frames[::every]:
        x = np.asarray(raw, dtype=float) / 10
        ideal = count * (count - 1) / 2 / side**3
        for i in range(count - 1):
            d = x[i + 1 :] - x[i]
            d -= side * np.rint(d / side)
            r = np.sqrt((d * d).sum(axis=1))
            counts += np.histogram(r, bins=bins, range=(0, limit))[0] / ideal
        used += 1
    edges = np.linspace(0, limit, bins + 1)
    shells = 4 / 3 * math.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
    centres = (edges[1:] + edges[:-1]) / 2
    return [
        (float(r), float(g)) for r, g in zip(centres, counts / shells / used, strict=True)
    ]


def diffusion(
    path: Path, first_step: int, *, blocks: int = 5
) -> tuple[float, float, tuple[float, float]]:
    """Return the self-diffusion coefficient in nm^2/ps, its error and the fitted times.

    The saved frames are unwrapped by the nearest image and freed from the drift of the
    centre of mass. Each block gives one slope of the mean square displacement between a
    tenth and a half of its length. The error is that of the mean of the blocks.
    """
    np = import_module("numpy")
    way, apart, size = _paths(path, first_step, blocks)
    lags = _window(size)
    slopes = []
    for k in range(blocks):
        part = way[k * size : (k + 1) * size]
        msd = [((part[n:] - part[:-n]) ** 2).sum(axis=2).mean() for n in lags]
        slopes.append(float(np.polyfit(np.asarray(lags) * apart, msd, 1)[0]) / 6)
    return *_of_blocks(slopes), (lags[0] * apart, lags[-1] * apart)


def _window(size: int) -> range:
    """Return the delays between a tenth and a half of a block of frames."""
    return range(max(2, size // 10), size // 2 + 1)


def _of_blocks(found: Sequence[float]) -> tuple[float, float]:
    """Return the mean of the blocks and its standard error."""
    n, mean = len(found), math.fsum(found) / len(found)
    return mean, math.sqrt(math.fsum((s - mean) ** 2 for s in found) / n / (n - 1))


def _paths(path: Path, first_step: int, blocks: int) -> tuple[Any, float, int]:
    """Return the paths in nm, the time between two frames in ps and the frames of a block."""
    np = import_module("numpy")
    times, sides, frames = [], [], []
    with path.open(encoding="ascii") as lines:
        for head in lines:
            info = next(lines)
            rows = [next(lines) for _ in range(int(head))]
            if int(re.search(r" step=(\d+)", info)[1]) >= first_step:  # type: ignore[index]
                times.append(float(re.search(r" time_ps=(\S+)", info)[1]))  # type: ignore[index]
                sides.append(float(info.split('"')[1].split()[0]) / 10)
                frames.append(np.asarray([r.split()[1:] for r in rows], dtype=float))
    size = len(frames) // blocks
    if size < 20:
        raise ValueError(
            f"Diffusion needs {20 * blocks} saved frames, found {len(frames)}."
        )
    x = np.asarray(frames) / 10
    side = np.asarray(sides)[1:, None, None]
    step = np.diff(x, axis=0)
    step -= side * np.rint(step / side)
    # The nearest image is right as long as no coordinate changes by half a side.
    if float(np.abs(step).max()) > 0.45 * min(sides):
        raise ValueError("Atoms move too far between two saved frames to be followed.")
    way = np.concatenate([np.zeros_like(x[:1]), np.cumsum(step, axis=0)])
    way -= way.mean(axis=1, keepdims=True)
    return way, (times[-1] - times[0]) / (len(times) - 1), size


@dataclass(frozen=True)
class GreenKubo:
    """The self-diffusion coefficient from velocities, and how it grows with the integral."""

    value: float  # nm^2/ps
    error: float
    window: tuple[float, float]  # ps, where the integral ends
    curve: tuple[tuple[float, float, float], ...] = field(repr=False)
    """Delay in ps, velocity correlation in nm^2/ps^2, integral up to this delay in nm^2/ps."""


def green_kubo(
    path: Path,
    speeds: Path,
    first_step: int,
    *,
    end: float | None = None,
    blocks: int = 5,
) -> GreenKubo:
    """Integrate the correlation of the velocities, D = 1/3 of the integral of <v(0) v(t)>.

    The integral of a velocity is the way of the atom. So the integral up to t is the mean of
    v(0) times the way from 0 to t, without a sum over small time steps. Both ends of each way
    count, because the motion is the same backwards. Without an end the integral is averaged
    over the delays that the mean square displacement uses, where it no longer grows.
    """
    np = import_module("numpy")
    way, apart, size = _paths(path, first_step, blocks)
    v = np.asarray([x for step, x in _dump_columns(speeds) if step >= first_step]) * 100
    if len(v) != len(way):
        raise ValueError("The velocities do not belong to the saved frames.")
    v -= v.mean(axis=1, keepdims=True)
    last = size // 2
    if end is not None:
        near = round(end / apart)
        if near < 1 or near > last:
            raise ValueError(
                f"The integral can end between {apart:.3g} and {last * apart:.3g} ps in "
                f"this run, not at {end:g} ps."
            )
        window = range(near, near + 1)
    else:
        window = _window(size)
    curves, correlation = [], []
    for k in range(blocks):
        w, u = way[k * size : (k + 1) * size], v[k * size : (k + 1) * size]
        rows, seen = [0.0], [float((u * u).sum(axis=2).mean())]
        for n in range(1, last + 1):
            both = u[:-n] + u[n:]
            rows.append(float((both * (w[n:] - w[:-n])).sum(axis=2).mean()) / 6)
            seen.append(float((u[:-n] * u[n:]).sum(axis=2).mean()))
        curves.append(rows)
        correlation.append(seen)
    value, error = _of_blocks(
        [math.fsum(c[n] for n in window) / len(window) for c in curves]
    )
    return GreenKubo(
        value,
        error,
        (window[0] * apart, window[-1] * apart),
        tuple(
            (
                n * apart,
                math.fsum(c[n] for c in correlation) / blocks,
                math.fsum(c[n] for c in curves) / blocks,
            )
            for n in range(last + 1)
        ),
    )


def find(engine: str) -> tuple[str, ...]:
    """Resolve an executable, honouring KIDEPOLKU_LMP and KIDEPOLKU_GMX."""
    variable, names = {
        "LAMMPS": ("KIDEPOLKU_LMP", ("lmp", "lmp_serial", "lmp_mpi")),
        "GROMACS": ("KIDEPOLKU_GMX", ("gmx", "gmx_mpi")),
    }[engine]
    chosen = os.environ.get(variable)
    for name in (chosen,) if chosen else names:
        if path := shutil.which(name):
            return (str(Path(path).absolute()),)
    if chosen:
        raise FileNotFoundError(
            f"{variable} is set to {chosen}, which is not a program that can run. "
            "Correct or remove it, then run: kidepolku doctor --test"
        )
    raise FileNotFoundError(
        f"{engine} was not found. Install it, activate its environment or set {variable} "
        "to its full path. Then run: kidepolku doctor --test"
    )


class Stopped(RuntimeError):
    """The researcher stopped the run. Files written so far are kept."""


def _run(
    engine: str,
    args: list[str],
    folder: Path,
    log: str,
    stop: Event | None,
    stdin: str = "",
) -> None:
    """Run one engine command to the end, or terminate it when stop is set."""
    env = dict(os.environ, GMX_MAXBACKUP="-1")
    # Each engine gets its thread count from the study, never from the calling shell.
    env.pop("OMP_NUM_THREADS", None)
    with (
        (folder / log).open("xb") as out,
        subprocess.Popen(
            args,
            stdin=subprocess.PIPE,
            cwd=folder,
            stdout=out,
            stderr=subprocess.STDOUT,
            env=env,
        ) as process,
    ):
        assert process.stdin is not None
        try:
            process.stdin.write(stdin.encode())
            process.stdin.close()
        except BrokenPipeError:
            pass  # The engine already exited. Its code and log explain why.
        while True:
            try:
                code = process.wait(0.2)
                break
            except subprocess.TimeoutExpired:
                if stop is None or not stop.is_set():
                    continue
                process.terminate()
                try:
                    process.wait(10)
                except subprocess.TimeoutExpired:
                    process.kill()
                raise Stopped(f"Stopped. Partial files are in {folder}.") from None
    if code:
        raise RuntimeError(
            f"{engine} stopped with code {code}. Inspect {folder / log}."
            f"{native_error(folder / log)}"
        )


# LAMMPS


def lammps_files(fluid: Fluid) -> dict[str, str]:
    """Render the deck and data file in units real."""
    side = 10 * fluid.side
    rows = [
        "Kidepolku Lennard-Jones fluid (real units)",
        "",
        f"{len(fluid.positions)} atoms",
        "1 atom types",
        "",
        *(f"0 {side:.15g} {axis}lo {axis}hi" for axis in "xyz"),
        "",
        "Masses",
        "",
        f"1 {fluid.mass:.16g}",
        "",
        "Atoms # atomic",
        "",
        *(
            f"{i} 1 {10 * x:.15g} {10 * y:.15g} {10 * z:.15g}"
            for i, (x, y, z) in enumerate(fluid.positions, 1)
        ),
        "",
        "Velocities",
        "",
        *(
            f"{i} {x / 100:.17g} {y / 100:.17g} {z / 100:.17g}"
            for i, (x, y, z) in enumerate(fluid.velocities(), 1)
        ),
    ]
    t = f"{fluid.temperature:.16g}"
    fix = "nve"
    if fluid.ensemble != "NVE":
        fix = f"nvt temp {t} {t} {1000 * fluid.thermostat_time:.16g}"
    if fluid.pressure is not None:
        p = f"{fluid.pressure / _ATM:.16g}"
        fix = fix.replace("nvt", "npt") + f" iso {p} {p} {1000 * fluid.barostat_time:.16g}"
    pair = f"""pair_style lj/cut {10 * fluid.cutoff:.15g}
pair_coeff 1 1 {fluid.epsilon / _KCAL:.16g} {10 * fluid.sigma:.15g}
pair_modify shift yes tail no"""
    if fluid.table:
        pair = f"""pair_style table linear {fluid.table.points}
pair_coeff 1 1 {fluid.table.name} {fluid.table.section}"""
    speeds = ""
    if fluid.speeds:
        speeds = f"""dump speeds all custom {fluid.frame_stride} velocity.dump id vx vy vz
dump_modify speeds sort id format float %.10g
"""
    before = ""
    if fluid.melt:
        # The results come from log.lammps. This part has a log of its own.
        hot, n = f"{fluid.melt[0]:.16g}", fluid.melt[1]
        hold = f"fix integrate all nvt temp {hot} {{}} {1000 * fluid.thermostat_time:.16g}"
        before = f"""# Melt at {hot} K, then cool down. Not part of the results.
log melt.log
thermo {max(1, n // 100)}
{hold.format(hot)}
run {n}
{hold.format(t)}
run {n}
reset_timestep 0
log log.lammps append
"""
    deck = f"""# Kidepolku fluid. Written for units real.
units real
atom_style atomic
boundary p p p
read_data system.data
{pair}
neigh_modify delay 0 every 1 check yes
timestep {1000 * fluid.timestep:.16g}
{before}fix integrate all {fix}
thermo {fluid.stride}
thermo_style custom step temp press pe ke vol
thermo_modify norm no lost error format float %.16g
dump frames all custom {fluid.frame_stride} trajectory.dump id x y z
dump_modify frames sort id pbc yes format float %.10g
{speeds}run {fluid.steps}
"""
    files = {"in.lammps": deck, "system.data": "\n".join(rows) + "\n"}
    return files | ({fluid.table.name: fluid.table.text} if fluid.table else {})


def _lammps_series(path: Path) -> tuple[str, Series]:
    series = Series.empty()
    header = ["Step", "Temp", "Press", "PotEng", "KinEng", "Volume"]
    with path.open(encoding="utf-8") as lines:
        version = next(lines, "").strip()
        if not version.startswith("LAMMPS ("):
            raise ValueError("Expected the LAMMPS version in the log header.")
        if not any(line.split() == header for line in lines):
            raise ValueError("The LAMMPS log has no thermodynamic table.")
        for line in lines:
            if line.startswith("Loop time"):
                return version, series
            fields = line.split()
            if not fields or fields[0] == "WARNING:":
                continue
            if len(fields) != 6:
                raise ValueError(f"Malformed LAMMPS row: {line.strip()[:80]}")
            t, p, u, k, v = map(float, fields[1:])
            series.add(int(fields[0]), t, p * _ATM, u * _KCAL, k * _KCAL, v / 1000)
    raise ValueError("The LAMMPS run did not finish. Inspect log.lammps.")


def _dump_frames(path: Path) -> Iterator[tuple[int, float, list[Vector]]]:
    with path.open(encoding="utf-8") as lines:
        for head in lines:
            if head.strip() != "ITEM: TIMESTEP":
                raise ValueError("Unexpected line in the LAMMPS trajectory.")
            step = int(next(lines))
            next(lines)
            count = int(next(lines))
            next(lines)
            bounds = [tuple(map(float, next(lines).split())) for _ in range(3)]
            next(lines)
            side = (bounds[0][1] - bounds[0][0]) / 10
            rows = []
            for _ in range(count):
                _, x, y, z = next(lines).split()
                rows.append(
                    (
                        (float(x) - bounds[0][0]) / 10,
                        (float(y) - bounds[1][0]) / 10,
                        (float(z) - bounds[2][0]) / 10,
                    )
                )
            yield step, side, rows


def _dump_columns(path: Path) -> Iterator[tuple[int, Any]]:
    """Read the step and the three columns behind the atom number of each saved frame."""
    np = import_module("numpy")
    with path.open(encoding="ascii") as lines:
        for head in lines:
            if head.strip() != "ITEM: TIMESTEP":
                raise ValueError("Unexpected line in the LAMMPS velocities.")
            step = int(next(lines))
            next(lines)
            count = int(next(lines))
            for _ in range(5):  # the bounds of the box and the names of the columns
                next(lines)
            rows = " ".join(next(lines) for _ in range(count)).split()
            yield step, np.asarray(rows, dtype=float).reshape(count, 4)[:, 1:]


def run_lammps(fluid: Fluid, directory: Path, stop: Event | None = None) -> FluidRun:
    """Integrate with velocity Verlet and, if requested, Nose-Hoover chains."""
    binary = find("LAMMPS")
    for name, text in lammps_files(fluid).items():
        (directory / name).write_text(text, encoding="utf-8", newline="\n")
    args = [*binary, "-in", "in.lammps", "-log", "log.lammps"]
    if fluid.cores > 1:
        args += ["-sf", "omp", "-pk", "omp", str(fluid.cores)]
    _run("LAMMPS", args, directory, "screen.txt", stop)
    version, series = _lammps_series(directory / "log.lammps")
    with (directory / "trajectory.xyz").open("x", encoding="ascii") as out:
        for step, side, rows in _dump_frames(directory / "trajectory.dump"):
            _frame(out, fluid, step, side, iter(rows))
    how = {
        "NVE": "",
        "NVT": ", Nose-Hoover chain",
        "NPT": ", Nose-Hoover chain and barostat",
    }
    return _finish(
        FluidRun(
            "LAMMPS",
            version,
            directory,
            fluid,
            series,
            "Velocity Verlet" + how[fluid.ensemble],
        ),
        [["lmp", *args[1:]]],
    )


# GROMACS


def gromacs_files(fluid: Fluid) -> dict[str, str]:
    """Render coordinates, topology and controls with an explicit pair-list buffer."""
    n = len(fluid.positions)
    gro = ["Kidepolku fluid, nm and nm/ps", str(n)]
    for i, (pos, vel) in enumerate(
        zip(fluid.positions, fluid.velocities(), strict=True), 1
    ):
        fields = [f"{x:15.10f}" for x in pos] + [f"{v:15.11f}" for v in vel]
        if any(len(part) != 15 for part in fields):
            raise ValueError("A position or velocity exceeds the GRO field width.")
        gro.append(f"{i:5d}{'LJ':<5}{'X':>5}{i:5d}" + "".join(fields))
    gro.append(" ".join([f"{fluid.side:.12f}"] * 3))
    top = f"""[ defaults ]
1 2 no
[ atomtypes ]
X {fluid.mass} 0 A {fluid.sigma} {fluid.epsilon}
[ moleculetype ]
LJ 0
[ atoms ]
1 X 1 LJ X 1 0 {fluid.mass}
[ system ]
Kidepolku fluid
[ molecules ]
LJ {n}
"""
    # An atom needs ten steps at five times the thermal speed to cross half the buffer.
    # Small cells have no room for it and rebuild the list at every step instead.
    speed = 5 * math.sqrt(R * fluid.temperature / fluid.mass)
    buffer = max(0.05, 20 * fluid.timestep * speed)
    margin = 0.97 if fluid.ensemble == "NPT" else 1.0
    roomy = 2 * (fluid.cutoff + buffer) < margin * fluid.side
    controls = {
        "integrator": "md-vv",
        "nsteps": fluid.steps,
        "dt": f"{fluid.timestep:.12g}",
        "tcoupl": "no",
        "pcoupl": "no",
        "constraints": "none",
        "comm-mode": "Linear",
        "nstcomm": 10 * fluid.stride,
        "gen-vel": "no",
        "ld-seed": fluid.seed,
        "continuation": "no",
        "pbc": "xyz",
        "cutoff-scheme": "Verlet",
        "nstlist": 10 if roomy else 1,
        "verlet-buffer-tolerance": -1,
        "rlist": f"{fluid.cutoff + (buffer if roomy else 0):.12g}",
        "coulombtype": "Cut-off",
        "rcoulomb": f"{fluid.cutoff:.12g}",
        "vdwtype": "Cut-off",
        "vdw-modifier": "Potential-shift",
        "rvdw": f"{fluid.cutoff:.12g}",
        "DispCorr": "no",
        "nstxout": fluid.frame_stride,
        "nstvout": 0,
        "nstfout": 0,
        "nstenergy": fluid.stride,
        "nstcalcenergy": fluid.stride,
        "nstlog": max(fluid.stride, fluid.steps // 10 // fluid.stride * fluid.stride),
    }
    if fluid.ensemble != "NVE":
        controls |= {
            "tcoupl": "v-rescale",
            "tc-grps": "System",
            "tau-t": f"{fluid.thermostat_time:.12g}",
            "ref-t": f"{fluid.temperature:.12g}",
            "nsttcouple": 1,
        }
    if fluid.pressure is not None:
        controls |= {
            "pcoupl": "C-rescale",
            "pcoupltype": "isotropic",
            "nstpcouple": 10,
            "tau-p": f"{fluid.barostat_time:.12g}",
            # A liquid-like value. It sets the barostat rate, never the average volume.
            "compressibility": "2e-4",
            "ref-p": f"{10 * fluid.pressure:.12g}",
        }
    mdp = "".join(f"{k} = {v}\n" for k, v in controls.items())
    return {"system.gro": "\n".join(gro) + "\n", "system.top": top, "run.mdp": mdp}


_TERMS = ("Potential", "Kinetic En.", "Temperature", "Pressure", "Volume")


def _gromacs_series(path: Path, fluid: Fluid) -> Series:
    series = Series.empty()
    legends: dict[int, str] = {}
    fixed = fluid.side**3
    with path.open(encoding="utf-8") as lines:
        for line in lines:
            if line[0] in "@#":
                if match := re.match(r'@\s+s(\d+)\s+legend\s+"([^"]+)"', line):
                    legends[int(match[1])] = match[2]
                continue
            fields = [float(x) for x in line.split()]
            if len(fields) != len(legends) + 1:
                raise ValueError("Malformed GROMACS energy table.")
            row = {legends[i]: x for i, x in enumerate(fields[1:])}
            if not set(_TERMS[:4]) <= row.keys():
                raise ValueError("GROMACS did not report every requested energy term.")
            series.add(
                round(fields[0] / fluid.timestep),
                row["Temperature"],
                row["Pressure"] / 10,
                row["Potential"],
                row["Kinetic En."],
                row.get("Volume", fixed),
            )
    return series


def trr_frames(
    path: Path, *, sides: bool = False, forces: bool = False
) -> Iterator[tuple[int, Any, list[Vector]]]:
    """Read positions or forces from a GROMACS TRR file, a plain big-endian XDR format.

    The second item is the side of a cube, or all three sides if requested.
    """
    with path.open("rb") as stream:
        while head := stream.read(8):
            if len(head) != 8 or struct.unpack(">2i", head)[0] != 1993:
                raise ValueError("Not a GROMACS TRR trajectory.")
            length = struct.unpack(">i", stream.read(4))[0]
            stream.read((length + 3) // 4 * 4)
            sizes = struct.unpack(">13i", stream.read(52))
            box, x_size, v_size, f_size = sizes[2], sizes[7], sizes[8], sizes[9]
            count, step = sizes[10], sizes[11]
            wide = box == 72 or (x_size == 24 * count)
            code, width = ("d", 8) if wide else ("f", 4)
            stream.read(2 * width)
            cell = struct.unpack(f">9{code}", stream.read(box))
            stream.read(sum(sizes[3:7]))
            if forces:
                stream.read(x_size + v_size)
            size = f_size if forces else x_size
            raw = stream.read(size)
            if len(raw) != size or size != 3 * width * count:
                raise ValueError("Truncated GROMACS trajectory.")
            flat = struct.unpack(f">{3 * count}{code}", raw)
            if not forces:
                stream.read(v_size + f_size)
            box_sides = (cell[0], cell[4], cell[8]) if sides else cell[0]
            yield step, box_sides, [flat[i : i + 3] for i in range(0, 3 * count, 3)]


def run_gromacs(fluid: Fluid, directory: Path, stop: Event | None = None) -> FluidRun:
    """Integrate with velocity Verlet, stochastic rescaling and a stochastic cell."""
    binary = find("GROMACS")
    for name, text in gromacs_files(fluid).items():
        (directory / name).write_text(text, encoding="ascii", newline="\n")
    grompp = ["grompp", "-f", "run.mdp", "-p", "system.top", "-c", "system.gro"]
    # One rank with OpenMP threads works in thread-MPI and in external MPI builds.
    mdrun = ["mdrun", "-deffnm", "run", "-ntomp", str(fluid.cores), "-nb", "cpu"]
    if not Path(binary[0]).name.startswith("gmx_mpi"):
        mdrun += ["-ntmpi", "1"]
    terms = [t.replace(" ", "-") for t in _TERMS[: 5 if fluid.ensemble == "NPT" else 4]]
    energy = ["energy", "-f", "run.edr", "-o", "energy.xvg", "-dp", "-xvg", "xmgrace"]
    # Warnings about the short cutoff, buffer and thermostat are expected for this model.
    grompp += ["-o", "run.tpr", "-maxwarn", "4"]
    _run("GROMACS", [*binary, *grompp], directory, "grompp.txt", stop)
    text = (directory / "grompp.txt").read_text(encoding="utf-8", errors="replace")
    modes = re.findall(r"degrees of freedom in T-Coupling group \S+ is (\S+)", text)
    if len(modes) != 1 or float(modes[0]) != fluid.degrees:
        raise ValueError("GROMACS counts different degrees of freedom. Inspect grompp.txt.")
    _run("GROMACS", [*binary, *mdrun], directory, "mdrun.txt", stop)
    _run(
        "GROMACS",
        [*binary, *energy],
        directory,
        "energy.txt",
        stop,
        "\n".join(terms) + "\n0\n",
    )
    log = (directory / "run.log").read_text(encoding="utf-8", errors="replace")
    version = re.search(r"(?m)^GROMACS version:\s*(\S+)", log)
    precision = re.search(r"(?m)^Precision:\s*(\S+)", log)
    if not version or not precision or "Finished mdrun" not in log:
        raise ValueError("The GROMACS run did not finish. Inspect run.log.")
    series = _gromacs_series(directory / "energy.xvg", fluid)
    with (directory / "trajectory.xyz").open("x", encoding="ascii") as out:
        for step, side, rows in trr_frames(directory / "run.trr"):
            _frame(out, fluid, step, side, iter(rows))
    how = {"NVE": "", "NVT": ", v-rescale", "NPT": ", v-rescale and C-rescale"}
    return _finish(
        FluidRun(
            "GROMACS",
            f"{version[1]} ({precision[1]} precision)",
            directory,
            fluid,
            series,
            "Velocity Verlet" + how[fluid.ensemble],
        ),
        [["gmx", *a] for a in (grompp, mdrun, energy)],
    )


# OpenMM


def run_openmm(fluid: Fluid, directory: Path, stop: Event | None = None) -> FluidRun:
    """Integrate with velocity Verlet or a Nose-Hoover chain on the CPU platform."""
    try:
        mm = import_module("openmm")
    except ImportError as exc:
        raise FileNotFoundError(
            "OpenMM was not found. Run: python -m pip install 'kidepolku[openmm]'"
        ) from exc
    try:
        return _propagate(mm, fluid, directory, stop)
    except mm.OpenMMException as exc:
        # Its own class is not a RuntimeError, so callers would miss a failed run.
        hint = ""
        if "no registered Platform" in str(exc):
            hint = (
                " Install it in a folder with plain English letters, such as C:\\Kidepolku."
            )
        raise RuntimeError(f"OpenMM stopped. {exc}{hint}") from exc


def _propagate(mm: Any, fluid: Fluid, directory: Path, stop: Event | None) -> FluidRun:
    u = mm.unit
    system = mm.System()
    side = fluid.side
    system.setDefaultPeriodicBoxVectors((side, 0, 0), (0, side, 0), (0, 0, side))
    # The scale parameter gives the virial. Its derivative at one is minus the sum of r.F.
    force = mm.CustomNonbondedForce(
        "4*epsilon*(x*(x-1)-xc*(xc-1));x=(sigma/(scale*r))^6;xc=(sigma/rc)^6"
    )
    for name, value in (
        ("epsilon", fluid.epsilon),
        ("sigma", fluid.sigma),
        ("rc", fluid.cutoff),
        ("scale", 1.0),
    ):
        force.addGlobalParameter(name, value)
    force.addEnergyParameterDerivative("scale")
    force.setNonbondedMethod(force.CutoffPeriodic)
    force.setCutoffDistance(fluid.cutoff)
    force.setUseLongRangeCorrection(False)
    system.addForce(force)
    fast = mm.NonbondedForce()
    for _ in fluid.positions:
        system.addParticle(fluid.mass)
        force.addParticle([])
        fast.addParticle(0, fluid.sigma, fluid.epsilon)
    if fluid.pressure is not None:
        barostat = mm.MonteCarloBarostat(10 * fluid.pressure, fluid.temperature, 25)
        barostat.setRandomNumberSeed(fluid.seed + 1)
        system.addForce(barostat)
    if fluid.ensemble == "NVE":
        integrator = mm.CustomIntegrator(fluid.timestep)
        integrator.addComputePerDof("v", "v+0.5*dt*f/m")
        integrator.addComputePerDof("x", "x+dt*v")
        integrator.addComputePerDof("v", "v+0.5*dt*f/m")
        name = "Velocity Verlet"
    else:
        # Langevin friction would slow diffusion. A dilute gas then keeps the density of its
        # starting grid for a nanosecond, and its energy was 9% off. The chain leaves the
        # motion almost free and gives coupling the same meaning as in LAMMPS.
        integrator = mm.NoseHooverIntegrator(
            fluid.temperature, 1 / fluid.thermostat_time, fluid.timestep
        )
        # This force also tells the chain that three modes of the centre of mass are fixed.
        system.addForce(mm.CMMotionRemover(1000))
        name = "Nose-Hoover chain"
        if fluid.pressure is not None:
            name += ", Monte Carlo barostat"
    samples: int | set[int] = -1
    if fluid.pressure is None:
        # The built-in force moves the atoms up to three times faster. A constant energy
        # shift leaves forces unchanged. The exact form above is evaluated for samples only.
        # NPT needs the shifted energy inside every volume move and keeps one force.
        fast.setNonbondedMethod(fast.CutoffPeriodic)
        fast.setCutoffDistance(fluid.cutoff)
        fast.setUseDispersionCorrection(False)
        system.addForce(fast)
        force.setForceGroup(1)
        integrator.setIntegrationForceGroups({0})
        samples = {1}
    platform = mm.Platform.getPlatformByName("CPU")
    options = {"Threads": str(fluid.cores), "DeterministicForces": "true"}
    context = mm.Context(system, integrator, platform, options)
    context.setPositions(fluid.positions)
    context.setVelocities(fluid.velocities())
    for label, item in (("system.xml", system), ("integrator.xml", integrator)):
        (directory / label).write_text(mm.XmlSerializer.serialize(item), encoding="utf-8")
    np = import_module("numpy")
    kj, nm3 = u.kilojoules_per_mole, u.nanometer**3
    factor = 2 / (fluid.degrees * R)
    series = Series.empty()
    with (directory / "trajectory.xyz").open("x", encoding="ascii") as out:
        for step in range(0, fluid.steps + 1, fluid.stride):
            if step:
                integrator.step(fluid.stride)
            if stop is not None and stop.is_set():
                raise Stopped(f"Stopped. Partial files are in {directory}.")
            keep = step % fluid.frame_stride == 0
            state = context.getState(
                getEnergy=True,
                getVelocities=True,
                getParameterDerivatives=True,
                getPositions=keep,
                groups=samples,
            )
            v = state.getVelocities(asNumpy=True)._value
            # The centre of mass carries no temperature. Remove its rounding error.
            k = float(0.5 * fluid.mass * np.sum((v - v.mean(axis=0)) ** 2))
            volume = state.getPeriodicBoxVolume().value_in_unit(nm3)
            virial = -state.getEnergyParameterDerivatives()["scale"]
            series.add(
                step,
                factor * k,
                (2 * k + virial) / (3 * volume) * _MPA,
                state.getPotentialEnergy().value_in_unit(kj),
                k,
                volume,
            )
            if keep:
                rows = state.getPositions(asNumpy=True)._value.tolist()
                _frame(out, fluid, step, volume ** (1 / 3), iter(rows))
        final = context.getState(getPositions=True, getVelocities=True)
    (directory / "final.xml").write_text(
        mm.XmlSerializer.serialize(final), encoding="utf-8"
    )
    return _finish(
        FluidRun("OpenMM", mm.version.full_version, directory, fluid, series, name),
        [["openmm", "CPU", json.dumps(options)]],
    )


ENGINES = {"LAMMPS": run_lammps, "OpenMM": run_openmm, "GROMACS": run_gromacs}
