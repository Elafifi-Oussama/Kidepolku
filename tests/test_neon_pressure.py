"""Independent packing, exact NVT windows, block estimates and campaign safeguards."""

import hashlib
import json
import math
import runpy
import shutil
import statistics
import subprocess
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import LAMMPS, K, MPa, NeonLiquid, angstrom, fs, g_per_cm3, kg, m, ps
from kidepolku.neon_pressure import _estimate, _minimum, _steps

ROOT = Path(__file__).parents[1]
P10 = NeonLiquid(1.20894944082 * g_per_cm3, seed=940038, atoms=1100)


@pytest.mark.parametrize(
    ("rho", "length"),
    [
        (1.18072682895, 48.420000277),
        (1.20894944082, 48.040245547),
        (1.235686235784, 47.691230546),
        (1.27228230127, 47.229509602),
    ],
)
def test_density(rho: float, length: float) -> None:
    liquid = NeonLiquid(rho * g_per_cm3, seed=7)
    assert liquid.atoms == 4000
    assert liquid.side.to(angstrom).value == pytest.approx(length, abs=1e-8)
    assert liquid.density.to(kg / m**3).value == pytest.approx(1000 * rho)


def test_packing_and_plan(tmp_path: Path) -> None:
    sim = P10.simulation()
    assert sim.system.inspect().atoms == 1100
    assert sim.system.first_overlap(2.94 * angstrom) is None
    assert sim == P10.simulation()
    assert sim.system != replace(P10, seed=940075).simulation().system
    plan = LAMMPS(directory=tmp_path, monitor_minimum=True).prepare(sim, steps=200000)
    text = (plan.directory / "in.lammps").read_text()
    assert "timestep 0.5" in text and "nvt temp 30.26 30.26 100" in text
    assert "fix sample all ave/time 100 1 100" in text
    assert "halt 1 v_min_pair < 1.21 error hard" in text
    assert "fix nearest all ave/time 1 1 1 c_closest" in text
    assert "one 5000 page 500000" in text
    assert "run 200000" in text
    meta = json.loads((tmp_path / "provenance.json").read_text())
    assert meta["backend"]["minimum_distance"]["every_steps"] == 1
    assert meta["backend"]["stress"]["samples"] == 2001


def test_reject_bad_inputs() -> None:
    for state in (
        replace(P10, density=1 * K),
        replace(P10, density=0 * g_per_cm3),
        replace(P10, seed=0),
        replace(P10, atoms=100),
        replace(P10, three_body=True),
    ):
        with pytest.raises(ValueError):
            state.simulation()
    for window in (0 * ps, 22 * fs, 1 * K):
        with pytest.raises(ValueError):
            P10.measure_pressure(backend=LAMMPS(), window=window)
    assert _steps(50 * ps) == 100000


def test_1001_pressure_values() -> None:
    data = [-1001.0] + [float(i) for i in range(10) for _ in range(100)]
    mean, se, n = _estimate(data, 100)
    assert mean == statistics.fmean(data)
    assert n == 10
    assert se == pytest.approx(statistics.stdev(range(10)) / math.sqrt(10))
    with pytest.warns(RuntimeWarning, match="Unresolved"):
        assert _estimate(data[:50], 10)[1] is None


def test_minimum_every_step(tmp_path: Path) -> None:
    header = "# Time-averaged data for fix nearest\n# TimeStep c_closest\n"
    path = tmp_path / "minimum.dat"
    path.write_text(header + "0 2.4\n1 1.21\n2 2.5\n")
    assert _minimum(path, 2) == 1.21
    for bad in ("1 1.209", "1 nan", "1 inf", "2 2", "1 2\n2 3", "1 2 extra", ""):
        path.write_text(header + f"0 2.4\n{bad}\n2 2.5\n")
        with pytest.raises(ValueError):
            _minimum(path, 2)


def test_tasks_and_incomplete_campaign(tmp_path: Path) -> None:
    example = runpy.run_path(str(ROOT / "examples/neon_pressure.py"))
    tasks = [example["state_for"](i) for i in range(40)]
    assert len({name for name, _ in tasks}) == 40
    assert len({state.seed for _, state in tasks}) == 40
    assert sum(state.three_body for _, state in tasks) == 20
    assert all(state.atoms == 4000 for _, state in tasks)
    assert tasks[15][0] == "P10-M3-r1" and tasks[15][1].seed == 941038
    with pytest.raises(ValueError):
        example["state_for"](5, pilot=True)
    with pytest.raises(FileNotFoundError):
        example["summarize"](tmp_path)
    pilot = tmp_path / tasks[0][0]
    pilot.mkdir()
    (pilot / "pressure.json").write_text('{"atoms":1100}')
    with pytest.raises(ValueError, match="full-size"):
        example["summarize"](tmp_path)
    with (
        patch.dict(
            example["summarize"].__globals__,
            {"_replica": lambda path, state: float(state.seed % 100)},
        ),
        patch("builtins.print") as print_call,
    ):
        candidates = example["summarize"](tmp_path)
    assert list(candidates) == list(example["STATES"])
    assert all(value.startswith("4 ") for value in candidates.values())
    assert print_call.call_count == 11
    first = print_call.call_args_list[1].args
    values = [float(state.seed % 100) for _, state in tasks[:5]]
    assert first[:2] == ("P05", "M1")
    assert first[2] == statistics.mean(values)
    assert first[3] == pytest.approx(statistics.stdev(values) / math.sqrt(5))
    assert first[4] == pytest.approx(first[2] + 0.617)
    assert first[5] == pytest.approx(math.hypot(first[3], 0.063))


@pytest.mark.skipif(not shutil.which("bash"), reason="requires bash")
def test_slurm_syntax() -> None:
    subprocess.run(["bash", "-n", str(ROOT / "examples/neon_pressure.sbatch")], check=True)


@pytest.mark.skipif(not shutil.which("lmp"), reason="optional LAMMPS")
def test_m1_density_window_and_distance(tmp_path: Path) -> None:
    with pytest.warns(RuntimeWarning):
        result = P10.measure_pressure(
            backend=LAMMPS(directory=tmp_path), equilibration=50 * fs, window=50 * fs
        )
    assert result.pressure.unit == MPa
    assert result.density.value == pytest.approx(P10.density.value)
    assert result.minimum_distance > 1.21 * angstrom
    assert result.samples == 2 and result.standard_error is None
    assert result.temperature.value > 0
    assert result.pressure.value == pytest.approx(
        statistics.mean(s.total.pressure.value for s in result.run.stress[1:])
    )
    meta = json.loads((tmp_path / "pressure.json").read_text())
    assert meta["first_step"] == 100 and meta["last_step"] == 200
    assert meta["stride_fs"] == 50 and meta["dangerous_builds"] == 0
    raw = (tmp_path / "minimum.dat").read_bytes()
    assert meta["files_sha256"]["minimum.dat"] == hashlib.sha256(raw).hexdigest()
    assert len(raw.splitlines()) == 203


def test_article_check_candidates() -> None:
    grade = runpy.run_path(str(ROOT / "examples/neon_pressure.py"))["article_check"]
    assert grade(True, True).startswith("1 ")
    assert grade(True, False) == "2 Partially reproduced (M1 only)"
    assert grade(False, True) == "2 Partially reproduced (M3 only)"
    assert grade(False, False).startswith("4 ")
