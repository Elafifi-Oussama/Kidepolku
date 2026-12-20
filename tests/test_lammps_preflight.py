"""Preflight and rendering must agree before LAMMPS touches the filesystem."""

from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import (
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
from kidepolku.lammps.inputs import render_inputs

ARGON = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
CONTROL = Simulation(
    System.from_atoms([ARGON] * 8, Box.cubic(2.2 * nm)).on_grid((2, 2, 2)),
    NVT(85 * K),
    1 * fs,
    42,
    LennardJones.for_substance("argon"),
)


@pytest.mark.parametrize("seed", [42, 1, 900_000_000])
def test_argon_control(seed: int) -> None:
    sim = replace(CONTROL, seed=seed)
    assert sim.check(LAMMPS()).ok
    files = render_inputs(sim, 100)
    assert "8 atoms" in files.data
    assert f"velocity all create 85 {seed} " in files.script
    assert "run 100" in files.script


@pytest.mark.parametrize(
    ("sim", "code"),
    [
        (replace(CONTROL, seed=0), "lammps.seed"),
        (replace(CONTROL, seed=None), "lammps.seed"),
        (replace(CONTROL, seed=900_000_001), "lammps.seed"),
        (replace(CONTROL, ensemble=NVE()), "lammps.initial_temperature"),
        (replace(CONTROL, potential=None), "lammps.potential"),
        (
            replace(
                CONTROL, potential=LennardJones.for_substance("argon", cutoff=1.1 * nm)
            ),
            "lammps.cutoff",
        ),
    ],
)
def test_rejection_before_io(sim: Simulation, code: str, tmp_path: Path) -> None:
    backend = LAMMPS(directory=tmp_path / "run")
    with (
        patch("kidepolku.lammps.runner.shutil.which") as lookup,
        patch("kidepolku.lammps.runner.subprocess.run") as launch,
    ):
        assert sim.check().ok  # Generic planning does not require LAMMPS inputs.
        report = sim.check(backend)
        assert not report.ok
        (error,) = [f for f in report.findings if f.severity == "error"]
        assert error.code == code and error.message and error.fix
        with pytest.raises(ValueError) as rendered:
            render_inputs(sim, 100)
        with pytest.raises(ValueError) as executed:
            sim.run(steps=100, backend=backend)
        assert str(error) in str(rendered.value)
        assert str(error) in str(executed.value)
        lookup.assert_not_called()
        launch.assert_not_called()
        assert not list(tmp_path.iterdir())
