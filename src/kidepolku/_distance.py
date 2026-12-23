"""One fixed GROMACS two-site distance pull without nonbonded interactions."""

import math
import re
from dataclasses import dataclass
from pathlib import Path

from ._engine import record
from ._portable import State
from .gromacs import _COMMANDS, GROMACS, _call, _inputs
from .molecule import magnitude
from .units import Quantity, kJ_per_mol, nm


@dataclass(frozen=True)
class DistanceReading:
    """Measured distance, energy and signed site forces along the positive x axis."""

    directory: Path
    distance: Quantity
    energy: Quantity
    forces_x: tuple[Quantity, Quantity]


def _sample(path: Path, label: str) -> float:
    text = path.read_text()
    rows = [
        row for row in text.splitlines() if row.strip() and not row.startswith(("@", "#"))
    ]
    if (
        len(rows) != 1
        or f'axis  label "{label}"' not in text
        or 'xaxis  label "Time (ps)"' not in text
    ):
        raise ValueError(f"Unexpected units or records in {path.name}.")
    time, value = map(float, rows[0].split())
    if time != 0 or not math.isfinite(value):
        raise ValueError("Expected finite pull values at step zero.")
    return value


def measure(
    engine: GROMACS, separation: Quantity, target: Quantity, spring: Quantity
) -> DistanceReading:
    """Use a 2 nm cell and one single-site group on either side of the spring."""
    x = magnitude(separation, nm, "Separation")
    r0 = magnitude(target, nm, "Target")
    k = magnitude(spring, kJ_per_mol / nm**2, "Spring")
    if k <= 0 or not 0.001 <= x < 0.98 or not 0 < r0 < 0.98:
        raise ValueError(
            "Specify a positive spring, separation in [0.001, 0.98) nm and target in (0, 0.98) nm."
        )
    zero = (0.0, 0.0, 0.0)
    state = State(
        ((0.1, 0.2, 0.3), (0.1 + x, 0.2, 0.3)),
        (zero, zero),
        39.948,
        (2.0, 2.0, 2.0),
        0.0,
        0.3405,
        0.8,
        0.001,
        0,
        {"seed": 42},
    )
    folder = _inputs(state, engine.directory)
    (folder / "sites.ndx").write_text("[ first ]\n1\n[ second ]\n2\n")
    with (folder / "run.mdp").open("a") as out:
        out.write(f"""pull = yes
pull-ngroups = 2
pull-ncoords = 1
pull-group1-name = first
pull-group2-name = second
pull-coord1-type = umbrella
pull-coord1-geometry = distance
pull-coord1-groups = 1 2
pull-coord1-start = no
pull-coord1-init = {r0}
pull-coord1-k = {k}
pull-nstxout = 1
pull-nstfout = 1
""")
    commands = (
        (*_COMMANDS[0], "-n", "sites.ndx"),
        _COMMANDS[1],
        _COMMANDS[2],
        ("dump", "-f", "run.trr"),
    )
    _call(engine, folder, commands, selection="Potential\n0\n")
    distance = _sample(folder / "run_pullx.xvg", "Position (nm)")
    pull = _sample(folder / "run_pullf.xvg", "Force (kJ/mol/nm)")
    energy = _sample(folder / "energy.xvg", "(kJ/mol)")
    rows = re.findall(
        r"(?m)^\s*f\[\s*(\d+)\]=\{([^}]+)\}", (folder / "dump.txt").read_text()
    )
    if [i for i, _ in rows] != ["0", "1"] or not math.isclose(distance, x, abs_tol=1e-6):
        raise ValueError("Expected two ordered sites at the supplied separation.")
    for (_, row), expected in zip(rows, (-pull, pull), strict=True):
        fx, fy, fz = map(float, row.split(","))
        if fy != 0 or fz != 0 or not math.isclose(fx, expected, rel_tol=2e-5, abs_tol=1e-5):
            raise ValueError("Unexpected signed site force.")
    unit = kJ_per_mol / nm
    first, second = (float(row.split(",")[0]) * unit for _, row in rows)
    record(
        folder,
        dict(
            engine="GROMACS",
            commands=commands,
            steps=0,
            group_ids=[1, 2],
            axis="x",
            box_nm=2,
            method="umbrella distance",
            target_nm=r0,
            separation_nm=x,
            k_kJ_mol_nm2=k,
            energy_kJ_mol=energy,
            forces_x_kJ_mol_nm=[first.value, second.value],
        ),
        (),
    )
    return DistanceReading(folder, distance * nm, energy * kJ_per_mol, (first, second))
