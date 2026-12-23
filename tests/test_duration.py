"""Physical duration has one exact meaning before engine translation."""

import shutil
import warnings
from dataclasses import replace
from pathlib import Path
from typing import Any

import pytest

from kidepolku import GROMACS, LAMMPS, Box, K, OpenMM, Simulation, Substance, fs, nm, ps


def test_duration(simulation: Simulation) -> None:
    sim = replace(simulation, timestep=2 * fs)
    assert sim.steps_for(100 * ps) == 50_000
    assert sim.run(duration=100 * ps).steps == sim.run(50_000).steps
    assert replace(sim, timestep=0.1 * fs).steps_for(0.3 * fs) == 3
    for span in (0 * ps, -2 * fs, 1 * nm, 1 * fs, 2.00000000001 * fs):
        with pytest.raises(ValueError):
            sim.run(duration=span)
    run: Any = sim.run
    for kwargs in (dict(steps=1, duration=2 * fs), dict(duration=5), {}):
        with pytest.raises(ValueError):
            run(**kwargs)


@pytest.mark.parametrize("engine", ["LAMMPS", "OpenMM", "GROMACS"])
def test_duration_native(tmp_path: Path, engine: str) -> None:
    plan = Substance("argon").dynamics(
        grid=(6, 6, 6),
        box=Box.cubic(2.2 * nm),
        initial_temperature=85 * K,
        timestep=2 * fs,
        seed=42,
    )
    if engine == "OpenMM":
        pytest.importorskip("openmm")
        backend: LAMMPS | GROMACS | OpenMM = OpenMM(tmp_path)
    else:
        if not shutil.which("lmp" if engine == "LAMMPS" else "gmx"):
            pytest.skip("Optional native engine")
        backend = (
            LAMMPS(directory=tmp_path)
            if engine == "LAMMPS"
            else GROMACS(directory=tmp_path)
        )
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=RuntimeWarning)
        run = plan.run(duration=0.02 * ps, backend=backend)
    assert (run.thermo[0].step, run.thermo[-1].step) == (0, 10)
    assert run.thermo[-1].step * plan.timestep == 0.02 * ps
