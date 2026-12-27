"""Checks around a run that the energy of the starting structure cannot make.

A torsion at its minimum has no energy, so its absence is not seen there. Masses and fixed
distances have no energy at all. The stages have input files of their own. Therefore a
shaken structure is verified as well, the masses are read back from the written files, and
the last frame of the run is compared with the independent energy.
"""

from __future__ import annotations

import json
import math
import re
from collections.abc import Iterator
from dataclasses import replace
from importlib import import_module
from pathlib import Path
from typing import Any

from ._reference import energies
from ._setup import Setup

SHAKE = 0.01  # nm, about the size of thermal vibrations


def shaken(setup: Setup) -> Setup:
    """Move every atom by up to SHAKE in a seeded direction, without native lines."""
    np = import_module("numpy")
    draw = np.random.default_rng(setup.seed + 7)
    step = draw.normal(size=(setup.atoms, 3))
    step /= np.linalg.norm(step, axis=1)[:, None]
    step *= SHAKE * draw.uniform(0.3, 1, setup.atoms)[:, None]
    return replace(setup, positions=setup.positions + step, native=())


def _openmm_masses(folder: Path) -> Iterator[float]:
    model = json.loads((folder / "model.json").read_text(encoding="utf-8"))
    for kind in model["molecules"]:
        yield from [s["mass"] for s in kind["sites"]] * kind["count"]


def _lammps_masses(folder: Path) -> Iterator[float]:
    parts = re.split(
        r"(?m)^(Masses|Atoms # full|Velocities)$",
        (folder / "system.data").read_text("utf-8"),
    )
    body = dict(zip(parts[1::2], parts[2::2], strict=True))
    kinds = {
        r.split()[0]: float(r.split()[1]) for r in body["Masses"].split("\n") if r.strip()
    }
    for row in body["Atoms # full"].split("\n"):
        if row.strip():
            yield kinds[row.split()[2]]


def _gromacs_masses(folder: Path) -> Iterator[float]:
    section, name = "", ""
    masses: dict[str, list[float]] = {}
    for line in (folder / "system.top").read_text("utf-8").split("\n"):
        words = line.split(";")[0].split()
        if not words or words[0].startswith("#"):
            continue
        if words[0] == "[":
            section = words[1]
        elif section == "moleculetype":
            name = words[0]
            masses[name] = []
        elif section == "atoms":
            masses[name].append(float(words[7]))
        elif section == "molecules":
            yield from masses[words[0]] * int(words[1])


def check_masses(setup: Setup, engine: str, folder: Path) -> None:
    """Read the mass of every atom back from the files that the engine reads."""
    reader = {
        "LAMMPS": _lammps_masses,
        "GROMACS": _gromacs_masses,
        "OpenMM": _openmm_masses,
    }[engine]
    found = list(reader(folder))
    wanted = [s.mass for s in setup.sites]
    if len(found) != len(wanted) or any(
        not math.isclose(a, b, rel_tol=1e-5) for a, b in zip(found, wanted, strict=True)
    ):
        raise ValueError(
            f"The files for {engine} hold other masses than the study. Nothing was simulated."
        )


def check_distances(np: Any, setup: Setup, engine: str, x: Any) -> None:
    """Measure every fixed distance in the last frame. x holds whole molecules."""
    first = 0
    for kind, n in setup.contents:
        size = len(kind.sites)
        part = x[first : first + n * size].reshape(n, size, 3)
        first += n * size
        for i, j, wanted in kind.constraints():
            length = np.linalg.norm(part[:, i] - part[:, j], axis=1)
            worst = float(length[np.abs(length - wanted).argmax()])
            if abs(worst - wanted) > 1e-3 * wanted:
                raise ValueError(
                    f"{engine}: {kind.sites[i].name}-{kind.sites[j].name} in {kind.name} is "
                    f"fixed at {wanted:.5g} nm, but the last frame has {worst:.5g} nm. Do not "
                    "use this run."
                )


def last_energy(setup: Setup, box: Any, x: Any) -> tuple[Setup, float]:
    """Return the state of the last frame and its independent energy in kJ/mol."""
    a, b, c = (float(side) for side in box)
    end = replace(setup, positions=x, box=(a, b, c))
    return end, math.fsum(energies(end).values())
