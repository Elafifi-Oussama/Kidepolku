"""Fresh starts with nonzero force and five preflight regressions."""

import csv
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
    Simulation,
    System,
    e,
    fs,
    g_per_mol,
    nm,
)

A = Atom("Ar", (1.89 * nm, 0.5 * nm, 0.5 * nm), 0 * e, 39.948 * g_per_mol)
B = replace(A, position=(0.251 * nm, 0.5 * nm, 0.5 * nm))
BOX = Box.orthorhombic(2 * nm, 2.2 * nm, 2.4 * nm)
PAIR = Simulation(
    System.from_atoms([A, B], BOX),
    NVE(initial_temperature=100 * K, shared_velocities=True),
    0.5 * fs,
    1709,
    LennardJones.for_substance("argon"),
)


@pytest.mark.parametrize(
    ("atoms", "code"),
    [
        ([A], "lammps.sites"),
        ([replace(A, mass=None), replace(B, mass=None)], "lammps.species"),
        ([A, replace(B, symbol="Ne", mass=20.1797 * g_per_mol)], "lammps.species"),
        ([replace(A, charge=1 * e), replace(B, charge=-1 * e)], "lammps.charge"),
    ],
)
def test_preflight_sites(atoms: list[Atom], code: str, tmp_path: Path) -> None:
    sim = replace(PAIR, system=System.from_atoms(atoms, BOX), ensemble=NVT(85 * K))
    backend = LAMMPS(directory=tmp_path / "rejected")
    assert sim.check().ok
    report = sim.check(backend)
    assert not report.ok and any(item.code == code for item in report.findings)
    with pytest.raises(ValueError, match=code):
        backend.prepare(sim, 3)
    assert not list(tmp_path.iterdir())


def test_xvg_resolution(tmp_path: Path) -> None:
    engine = GROMACS(directory=tmp_path / "deck")
    sim = replace(PAIR, timestep=0.0001 * fs)
    assert not sim.check(engine).ok and "gromacs.clock" in str(sim.check(engine))
    with pytest.raises(ValueError, match="gromacs.clock"):
        engine.prepare(sim, 3)
    assert not list(tmp_path.iterdir())
    edge = replace(PAIR, timestep=0.001 * fs)
    assert edge.check(engine).ok
    assert "continuation = no" in (engine.prepare(edge, 3) / "run.mdp").read_text()


@pytest.mark.skipif(not shutil.which("gmx"), reason="requires GROMACS")
def test_full_step_velocities(tmp_path: Path) -> None:
    with pytest.warns(RuntimeWarning, match="Too few"):
        PAIR.run(steps=3, backend=GROMACS(directory=tmp_path))
    with (tmp_path / "thermo.csv").open() as f:
        first = next(csv.DictReader(f))
    assert float(first["K"]) == pytest.approx(100, abs=0.0002)
    trr = pytest.importorskip("MDAnalysis.coordinates.TRR")
    with trr.TRRReader(str(tmp_path / "run.trr"), convert_units=False) as reader:
        frame = reader[0]
        assert abs(frame.forces[0][0]) > 10
        for line, actual in zip(
            (tmp_path / "system.gro").read_text().splitlines()[2:-1],
            frame.velocities,
            strict=True,
        ):
            assert list(actual) == pytest.approx(
                [float(line[j : j + 15]) for j in (65, 80, 95)], abs=3e-8
            )
