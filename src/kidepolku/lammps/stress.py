"""Instantaneous neon pressure tensors from LAMMPS in the campaign's NVT order."""

from dataclasses import dataclass
from math import fsum, isfinite
from pathlib import Path
from typing import NamedTuple

from .. import neon
from ..units import K, MPa, Quantity, fs
from . import real
from .parse import Thermo, Vector

FILENAME = "stress.dat"
COMPONENTS = ("xx", "yy", "zz", "xy", "xz", "yz")
_TITLE = "# Kidepolku units real: step K kcal/mol atm (xx yy zz xy xz yz)"
_SCALARS = ("c_thermo_temp", "c_thermo_pe", "c_thermo_press")
_TOLERANCE = 1e-8  # atm, absolute channel closure limit from the campaign audit


class PressureTensor(NamedTuple):
    """Symmetric pressure tensor in MPa. Positive diagonal means compression."""

    xx: Quantity
    yy: Quantity
    zz: Quantity
    xy: Quantity
    xz: Quantity
    yz: Quantity

    @property
    def matrix(self) -> tuple[Vector, Vector, Vector]:
        """Expand the six independent entries in Cartesian order."""
        return (
            (self.xx, self.xy, self.xz),
            (self.xy, self.yy, self.yz),
            (self.xz, self.yz, self.zz),
        )

    @property
    def trace(self) -> Quantity:
        """Sum the three normal pressures."""
        return self.xx + self.yy + self.zz

    @property
    def pressure(self) -> Quantity:
        """Return the hydrostatic contribution, one third of the trace."""
        return self.trace / 3


@dataclass(frozen=True)
class StressSample:
    """One unaveraged sample. The scalar pressure comes directly from LAMMPS."""

    step: int
    time: Quantity
    temperature: Quantity
    potential_energy: Quantity
    pressure: Quantity
    total: PressureTensor
    kinetic: PressureTensor
    pair: PressureTensor
    damped_atm: PressureTensor | None
    short_range: PressureTensor | None

    @property
    def three_body(self) -> PressureTensor | None:
        """Combine the two classical Ne3 sectors. M1 has neither sector."""
        if self.damped_atm is None or self.short_range is None:
            return None
        return PressureTensor(
            *(a + b for a, b in zip(self.damped_atm, self.short_range, strict=True))
        )


def channels(three_body: bool) -> dict[str, str]:
    """Map named tensor channels to the LAMMPS pressure computes."""
    names = {"total": "thermo_press", "kinetic": "kinetic", "pair": "pair2"}
    if three_body:
        names.update(damped_atm="damp", short_range="short3")
    return names


def commands(every: int, three_body: bool) -> list[str]:
    """Use one sample per output, without changing thermo or trajectory stride."""
    lines = ["compute kinetic all pressure thermo_temp ke"]
    if three_body:
        lines += [
            "compute pair2 all pressure NULL pair/hybrid table",
            f"compute damp all pressure NULL pair/hybrid {neon.ATM_STYLE}",
            f"compute short3 all pressure NULL pair/hybrid {neon.SHORT_STYLE}",
        ]
    else:
        lines.append("compute pair2 all pressure NULL pair")
    tensors = " ".join(f"c_{name}[*]" for name in channels(three_body).values())
    lines.append(
        f"fix sample all ave/time {every} 1 {every} {' '.join(_SCALARS)} {tensors} "
        f'file {FILENAME} mode scalar format " %.17g" title1 "{_TITLE}"'
    )
    return lines


def read(
    path: Path,
    *,
    three_body: bool,
    every: int,
    steps: int,
    timestep: Quantity,
    thermo: tuple[Thermo, ...],
) -> tuple[StressSample, ...]:
    """Validate the raw layout, cadence, traces and sector sums before conversion."""
    names = channels(three_body)
    columns = [
        "TimeStep",
        *_SCALARS,
        *(f"c_{name}[{i}]" for name in names.values() for i in range(1, 7)),
    ]
    lines = path.read_text(encoding="ascii").splitlines()
    if len(lines) < 2 or lines[0] != _TITLE or lines[1].split() != ["#", *columns]:
        raise ValueError("Unexpected stress units or column order.")
    expected = range(0, steps + 1, every)
    if len(lines) - 2 != len(expected):
        raise ValueError("Missing or unexpected stress samples.")
    pressures = {r.step: r.pressure.value / real.PA_PER_ATM for r in thermo}
    samples = []
    for step, line in zip(expected, lines[2:], strict=True):
        fields = line.split()
        if len(fields) != len(columns) or fields[0] != str(step):
            raise ValueError(f"Expected stress step {step} and {len(columns)} columns.")
        values = list(map(float, fields[1:]))
        if not all(map(isfinite, values)):
            raise ValueError(f"Nonfinite stress data at step {step}.")
        temperature, pe, scalar = values[:3]
        tensors = [values[i : i + 6] for i in range(3, len(values), 6)]
        total = tensors[0]
        if abs(fsum(total[:3]) / 3 - scalar) >= _TOLERANCE:
            raise ValueError(f"Stress trace disagrees with pressure at step {step}.")
        if step in pressures and abs(pressures[step] - scalar) >= _TOLERANCE:
            raise ValueError(f"Stress pressure disagrees with thermo at step {step}.")
        for i, axis in enumerate(COMPONENTS):
            if abs(fsum(t[i] for t in tensors[1:]) - total[i]) >= _TOLERANCE:
                raise ValueError(f"Stress sectors disagree for {axis} at step {step}.")
        typed = {
            key: PressureTensor(*(real.pressure(v).to(MPa) for v in vector))
            for key, vector in zip(names, tensors, strict=True)
        }
        samples.append(
            StressSample(
                step,
                step * timestep.to(fs),
                temperature * K,
                real.energy(pe),
                real.pressure(scalar).to(MPa),
                typed["total"],
                typed["kinetic"],
                typed["pair"],
                typed.get("damped_atm"),
                typed.get("short_range"),
            )
        )
    return tuple(samples)
