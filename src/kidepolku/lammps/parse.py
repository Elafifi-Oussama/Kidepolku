"""Strict readers for the single-run log and orthorhombic custom dump we generate."""

import math
from collections.abc import Callable, Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

from ..units import K, Quantity
from . import real

Vector = tuple[Quantity, Quantity, Quantity]
Vectors = tuple[Vector, ...]


@dataclass(frozen=True)
class Thermo:
    """One step with temperature, pressure and extensive cell energies in molar units."""

    step: int
    temperature: Quantity
    pressure: Quantity
    potential_energy: Quantity
    kinetic_energy: Quantity
    total_energy: Quantity
    pair_energy: Quantity | None = None
    damped_atm_energy: Quantity | None = None
    short_range_energy: Quantity | None = None


@dataclass(frozen=True)
class Frame:
    """Wrapped coordinates and optional vectors ordered by atom IDs 1 through N."""

    step: int
    bounds: tuple[tuple[Quantity, Quantity], ...]
    positions: Vectors
    velocities: Vectors | None
    forces: Vectors | None
    image_flags: tuple[tuple[int, int, int], ...] | None = None


def parse_thermo(path: Path | str, *, three_body: bool = False) -> tuple[Thermo, ...]:
    """Read one completed thermo table with explicit units real and no normalization."""
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    if [line.split() for line in lines if line.split()[:1] == ["units"]] != [
        ["units", "real"]
    ]:
        raise ValueError("Expected one LAMMPS log with explicit 'units real'.")
    normalizations = [
        line.split()[:3] for line in lines if line.split()[:2] == ["thermo_modify", "norm"]
    ]
    if normalizations != [["thermo_modify", "norm", "no"]]:
        raise ValueError("Require 'thermo_modify norm no' for extensive cell energies.")
    columns = ["Step", "Temp", "Press", "PotEng", "KinEng", "TotEng"]
    if three_body:
        columns += ["c_m1", "c_atm", "c_short"]
    headers = [i for i, line in enumerate(lines) if line.split() == columns]
    if len(headers) != 1:
        raise ValueError(f"Expected one table with {' '.join(columns)}.")
    rows: list[Thermo] = []
    for i in range(headers[0] + 1, len(lines)):
        text = lines[i].strip()
        if text.startswith("Loop time") and rows:
            return tuple(rows)
        if not text or text.startswith("WARNING:"):
            continue
        try:
            fields = text.split()
            if len(fields) != len(columns):
                raise ValueError("Wrong number of thermo fields.")
            step, t, p, pe, ke, total = fields[:6]
            row = Thermo(
                int(step),
                float(t) * K,
                real.pressure(float(p)),
                real.energy(float(pe)),
                real.energy(float(ke)),
                real.energy(float(total)),
                *(real.energy(float(x)) for x in fields[6:]),
            )
        except ValueError as exc:
            raise ValueError(
                f"Malformed or nonfinite thermo data on log line {i + 1}."
            ) from exc
        if three_body:
            assert row.pair_energy is not None
            assert row.damped_atm_energy is not None
            assert row.short_range_energy is not None
            reconstructed = row.pair_energy + row.damped_atm_energy + row.short_range_energy
            if not math.isclose(
                reconstructed.value, row.potential_energy.value, rel_tol=1e-10, abs_tol=1e-9
            ):
                raise ValueError(f"M3 energy components disagree at step {row.step}.")
        if row.step < 0 or (rows and row.step <= rows[-1].step):
            raise ValueError("Thermo steps must increase strictly.")
        if not math.isclose(
            (row.potential_energy + row.kinetic_energy).value,
            row.total_energy.value,
            rel_tol=1e-10,
            abs_tol=1e-9,
        ):
            raise ValueError(
                f"Inconsistent total energy at step {row.step}. Check the thermo columns."
            )
        rows.append(row)
    raise ValueError("Incomplete thermo output. Inspect log.lammps for an interrupted run.")


def _vector(fields: list[str], start: int, convert: Callable[[float], Quantity]) -> Vector:
    return (
        convert(float(fields[start])),
        convert(float(fields[start + 1])),
        convert(float(fields[start + 2])),
    )


def _frame(lines: Iterator[str]) -> Frame:
    step = int(next(lines))
    if next(lines).strip() != "ITEM: NUMBER OF ATOMS":
        raise ValueError("Expected NUMBER OF ATOMS after dump timestep.")
    count = int(next(lines))
    if count < 1 or next(lines).strip() != "ITEM: BOX BOUNDS pp pp pp":
        raise ValueError("Expected a nonempty orthorhombic periodic dump.")
    bounds = []
    for _ in range(3):
        lo, hi = next(lines).split()
        lower, upper = real.position(float(lo)), real.position(float(hi))
        if lower >= upper:
            raise ValueError("Dump box lengths must be positive.")
        bounds.append((lower, upper))
    columns = next(lines).split()
    if columns[:6] != ["ITEM:", "ATOMS", "id", "x", "y", "z"]:
        raise ValueError("Use custom dump columns id x y z with unscaled positions.")
    v = ["vx", "vy", "vz"]
    f = ["fx", "fy", "fz"]
    images = columns[6:9] == ["ix", "iy", "iz"]
    extra = 3 if images else 0
    if columns[6 + extra :] not in ([], v, f, v + f):
        raise ValueError(
            "After id x y z use optional ix iy iz, then complete vx vy vz and/or fx fy fz."
        )
    flags: dict[int, tuple[int, int, int]] = {}
    positions: dict[int, Vector] = {}
    velocities: dict[int, Vector] = {}
    forces: dict[int, Vector] = {}
    for _ in range(count):
        fields = next(lines).split()
        if len(fields) != len(columns) - 2:
            raise ValueError("Dump atom row does not match the column count.")
        idx = int(fields[0])
        if idx in positions or not 1 <= idx <= count:
            raise ValueError("Require each atom ID from 1 to N exactly once per frame.")
        positions[idx] = _vector(fields, 1, real.position)
        if images:
            try:
                flags[idx] = (int(fields[4]), int(fields[5]), int(fields[6]))
            except ValueError as exc:
                raise ValueError("Image flags ix iy iz must be integers.") from exc
        if "vx" in columns:
            velocities[idx] = _vector(fields, 4 + extra, real.velocity)
        if "fx" in columns:
            forces[idx] = _vector(fields, len(fields) - 3, real.force)
    ids = range(1, count + 1)
    return Frame(
        step,
        tuple(bounds),
        tuple(positions[i] for i in ids),
        tuple(velocities[i] for i in ids) if velocities else None,
        tuple(forces[i] for i in ids) if forces else None,
        tuple(flags[i] for i in ids) if images else None,
    )


def parse_dump(path: Path | str, *, units: Literal["real"]) -> tuple[Frame, ...]:
    """Read a small custom trajectory. Dump headers do not encode the unit style."""
    if units != "real":
        raise ValueError("Only dumps explicitly identified as units real are supported.")
    frames: list[Frame] = []
    with Path(path).open(encoding="utf-8") as lines:
        for header in lines:
            if header.strip() != "ITEM: TIMESTEP":
                raise ValueError("Each dump frame must start with ITEM: TIMESTEP.")
            try:
                frame = _frame(lines)
            except StopIteration as exc:
                raise ValueError(
                    "Truncated dump. Check the last frame and LAMMPS log."
                ) from exc
            if frame.step < 0 or (frames and frame.step <= frames[-1].step):
                raise ValueError("Dump steps must increase strictly.")
            if frames and (
                len(frame.positions) != len(frames[0].positions)
                or frame.bounds != frames[0].bounds
            ):
                raise ValueError("Expected a fixed atom count and cell in NVE or NVT.")
            if frames and (frame.image_flags is None) != (frames[0].image_flags is None):
                raise ValueError("Use the same image flag columns in every frame.")
            frames.append(frame)
    if not frames:
        raise ValueError("Empty trajectory. Check the dump interval and run status.")
    return tuple(frames)
