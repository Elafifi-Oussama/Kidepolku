"""Cross-engine state, explicit restrictions and real short-path comparisons."""

import csv
import importlib.util
import math
import shutil
from dataclasses import replace
from pathlib import Path

import pytest

from kidepolku import (
    GROMACS,
    LAMMPS,
    NVE,
    NVT,
    Atom,
    Box,
    K,
    LennardJones,
    OpenMM,
    Simulation,
    System,
    e,
    fs,
    g_per_mol,
    kJ_per_mol,
    nm,
)
from kidepolku._portable import initial_state


def study() -> Simulation:
    atom = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
    return Simulation(
        system=System.from_atoms([atom] * 216, Box.cubic(2.2 * nm)).on_grid((6, 6, 6)),
        ensemble=NVE(initial_temperature=85 * K, shared_velocities=True),
        timestep=1 * fs,
        seed=42,
        potential=LennardJones.for_substance("argon"),
    )


def test_velocity_units_and_momentum(tmp_path: Path) -> None:
    sim = study()
    state = initial_state(sim, 100)
    assert state.velocities == initial_state(sim, 10).velocities
    assert state.velocities != initial_state(replace(sim, seed=18), 100).velocities
    assert all(abs(math.fsum(axis)) < 1e-12 for axis in zip(*state.velocities, strict=True))
    ke = 0.5 * 39.948 * math.fsum(v * v for vector in state.velocities for v in vector)
    assert ke == pytest.approx(0.5 * 3 * 215 * 0.00831446261815324 * 85, rel=1e-12)
    plan = LAMMPS(directory=tmp_path).prepare(sim, 100)
    assert "velocity all create" not in (plan.directory / "in.lammps").read_text()
    velocities = (
        (tmp_path / "system.data").read_text().split("Velocities")[1].strip().splitlines()
    )
    for line, expected in zip(velocities, state.velocities, strict=True):
        assert tuple(float(v) * 100 for v in line.split()[1:]) == pytest.approx(expected)


@pytest.mark.parametrize("backend", [OpenMM(), GROMACS()])
def test_not_portable(backend: OpenMM | GROMACS) -> None:
    sim = study()
    assert sim.check(backend).ok
    for changed in (
        replace(sim, ensemble=NVT(85 * K)),
        replace(sim, ensemble=NVE(initial_temperature=85 * K)),
        replace(sim, potential=LennardJones.for_substance("argon", shift=False)),
        replace(sim, potential=LennardJones.for_substance("argon", cutoff=1.1 * nm)),
        replace(sim, seed=None),
        replace(
            sim,
            system=System.from_atoms(
                [Atom("Ar", mass=39.948 * g_per_mol)] * 8, Box.cubic(2.2 * nm)
            ).on_grid((2, 2, 2)),
        ),
    ):
        assert not changed.check(backend).ok
        with pytest.raises(ValueError):
            changed.run(100, backend=backend)


@pytest.mark.skipif(
    not (
        shutil.which("lmp") and shutil.which("gmx") and importlib.util.find_spec("openmm")
    ),
    reason="Three optional engines required",
)
def test_three_engines(tmp_path: Path) -> None:
    sim = study()
    reference = sim.run(
        100, LAMMPS(directory=tmp_path / "lmp", thermo_every=1, dump_every=1, block_size=10)
    )
    for backend in (
        OpenMM(directory=tmp_path / "omm"),
        GROMACS(directory=tmp_path / "gmx"),
    ):
        run = sim.run(100, backend)
        with (run.directory / "thermo.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == len(reference.thermo) == 101
        for row, ref in zip(rows, reference.thermo, strict=True):
            assert float(row["potential_kJ_mol"]) == pytest.approx(
                ref.potential_energy.to(kJ_per_mol).value, abs=0.02
            )
            assert float(row["kinetic_kJ_mol"]) == pytest.approx(
                ref.kinetic_energy.to(kJ_per_mol).value, abs=0.02
            )
            assert abs(float(row["K"]) - ref.temperature.value) < 0.02
            assert abs(float(row["Pa"]) - ref.pressure.value) < 20000
        assert [r.name for r in run.results] == [r.name for r in reference.results]
        assert all(r.uncertainty is not None for r in run.results)
