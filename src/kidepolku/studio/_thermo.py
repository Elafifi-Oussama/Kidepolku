"""Read labelled engine output without running an engine or inferring units."""

from __future__ import annotations

import csv
import math
import re
from pathlib import Path

from ..gromacs import _read_xvg
from ..units import K, MPa, Quantity, fs, g_per_cm3, kJ_per_mol, nm, ps
from ._science import Data, _integer, _number

_COLUMNS = {
    "Potential Energy (kJ/mole)": ("potential_energy", kJ_per_mol),
    "Kinetic Energy (kJ/mole)": ("kinetic_energy", kJ_per_mol),
    "Total Energy (kJ/mole)": ("total_energy", kJ_per_mol),
    "Temperature (K)": ("temperature", K),
    "Box Volume (nm^3)": ("volume", nm**3),
    "Density (g/mL)": ("density", g_per_cm3),
}


def state_data(path: Path, metric: str) -> tuple[list[int], list[Quantity], list[Quantity]]:
    """Read the numeric subset of OpenMM's comma-separated StateDataReporter."""
    lines = path.read_text(encoding="utf-8-sig").splitlines()
    if not 3 <= len(lines) <= 2001 or not lines[0].startswith('#"Step",'):
        raise ValueError(
            "Select an OpenMM StateDataReporter CSV with 2–2000 rows and Step, Time (ps)."
        )
    try:
        labels = next(csv.reader([lines[0][1:]], strict=True))
        rows = list(csv.reader(lines[1:], strict=True))
    except csv.Error as exc:
        raise ValueError("Malformed OpenMM reporter CSV.") from exc
    if (
        labels[:2] != ["Step", "Time (ps)"]
        or len(labels) != len(set(labels))
        or any(name not in _COLUMNS for name in labels[2:])
        or len(rows) != len(lines) - 1
    ):
        raise ValueError(
            "Require Step, Time (ps) and unique supported OpenMM columns with explicit units."
        )
    fields = [_COLUMNS[name] for name in labels[2:]]
    if metric not in {key for key, _ in fields}:
        raise ValueError("This OpenMM reporter did not record the selected measurement.")
    steps, times, values = [], [], []
    for row in rows:
        if len(row) != len(labels) or not re.fullmatch(r"[0-9]{1,16}", row[0]):
            raise ValueError("Malformed OpenMM sample or step.")
        steps.append(int(row[0]))
        times.append(float(row[1]) * ps)
        data = {
            key: float(x) * unit for (key, unit), x in zip(fields, row[2:], strict=True)
        }
        if any(
            q.value < 0
            for key, q in data.items()
            if key in ("temperature", "kinetic_energy", "density")
        ) or ("volume" in data and data["volume"].value <= 0):
            raise ValueError(
                "Invalid OpenMM temperature, kinetic energy, volume or density."
            )
        if data.keys() >= {
            "potential_energy",
            "kinetic_energy",
            "total_energy",
        } and not math.isclose(
            data["total_energy"].value,
            (data["potential_energy"] + data["kinetic_energy"]).value,
            rel_tol=1e-10,
            abs_tol=1e-8,
        ):
            raise ValueError("Inconsistent OpenMM energy components.")
        values.append(data[metric])
    dt = (times[-1].value - times[0].value) / (len(times) - 1)
    if (
        times[0].value < 0
        or dt <= 0
        or any(
            not math.isclose(b.value - a.value, dt, rel_tol=1e-8)
            for a, b in zip(times, times[1:], strict=False)
        )
    ):
        raise ValueError("Require increasing, regularly spaced OpenMM times in ps.")
    return steps, times, values


def energy_xvg(
    path: Path, metric: str, settings: Data
) -> tuple[list[int], list[Quantity], list[Quantity]]:
    """Read a Kidepolku GROMACS cell report from step zero, one sample per step."""
    atoms = _integer(settings["atoms"], 2, 4000, "Atoms")
    dt = (_number(settings["timestep_fs"], 0.001, 1e6, "Timestep in fs") * fs).to(ps).value
    text = path.read_text(encoding="utf-8")
    n = sum(
        bool(s.strip()) and not s.lstrip().startswith(("@", "#")) for s in text.splitlines()
    )
    if not 2 <= n <= 2000 or any(
        len(re.findall(rf"(?m)^@\s+{a}axis\s+label\b", text)) != 1 for a in ("x", "y")
    ):
        raise ValueError(
            "Supply 2–2000 rows from a single labelled GROMACS energy.xvg file."
        )
    rows = _read_xvg(path, n - 1, dt, atoms)
    steps = [row.step for row in rows]
    values = [
        row.pressure.to(MPa) if metric == "pressure" else getattr(row, metric)
        for row in rows
    ]
    return steps, [step * dt * ps for step in steps], values
