"""Analytic controls, refusal tests and an independent audit of M26 evidence."""

import csv
import hashlib
import json
import math
import shutil
import statistics
from dataclasses import replace
from itertools import combinations
from pathlib import Path
from unittest.mock import patch

import m26
import pytest

import kidepolku as kp
from kidepolku._portable import initial_state
from kidepolku.lammps.parse import Thermo


def test_lattice_sum_and_kinetic_scale() -> None:
    """Compare the shell result with every minimum-image pair and actual velocities."""
    state = initial_state(m26.argon(1), 1000)
    pairs = []
    for p, q in combinations(state.positions, 2):
        r2 = sum(math.remainder(a - b, 2.2) ** 2 for a, b in zip(p, q, strict=True))
        if r2 < 0.85125**2:
            x = (0.3405**2 / r2) ** 3
            pairs.append(3.984 * x * (x - 1) + 0.016251623571456)
    assert len(pairs) == 6048
    assert math.fsum(pairs) == pytest.approx(m26.lattice_energy(), abs=1e-10)
    assert all(abs(math.fsum(axis)) < 1e-12 for axis in zip(*state.velocities, strict=True))
    kinetic = 39.948 * math.fsum(x * x for v in state.velocities for x in v) / 2
    assert kinetic == pytest.approx(m26.KINETIC, abs=1e-10)
    with pytest.raises(ValueError, match="state mismatch"):
        m26._max_error(state.velocities[::-1], state.velocities, 1e-6)


def test_second_order_control() -> None:
    """A smooth unit oscillator has fourfold RMS reduction at fixed duration."""
    series = []
    for dt in (2, 1, 0.5):
        h = dt / 20
        x, v = 1.0, 0.0
        energies = [0.5]
        for _ in range(int(1000 / dt)):
            v -= h * x / 2
            x += h * v
            v -= h * x / 2
            energies.append((x * x + v * v) / 2)
        series.append(m26.metrics(energies, dt))
    check = m26.refinement(series)
    assert check["rms_ratios"] == pytest.approx([4, 4], rel=0.02)
    assert check["finest_rms_below_coarsest"]
    assert not m26.refinement(series[::-1])["finest_rms_below_coarsest"]


@pytest.mark.parametrize("dt", [2, 1, 0.5])
def test_linear_ramp(dt: float) -> None:
    """An energy ramp has a known signed slope, net change and matched-clock RMS."""
    energies = [1000 - 0.05 * i * dt / 1000 for i in range(int(1000 / dt) + 1)]
    stats = m26.metrics(energies, dt)
    assert stats.net_kJ_mol == pytest.approx(-0.05, abs=1e-12)
    assert stats.slope_kJ_mol_ps == pytest.approx(-0.05, abs=1e-12)
    assert stats.rms_kJ_mol == pytest.approx(
        0.05 / 500 * math.sqrt((501**2 - 1) / 12), abs=1e-12
    )
    assert stats.peak_time_fs == 1000


def test_hidden_excursion_and_invalid_traces() -> None:
    """A transient spike between common samples must defeat a perfect endpoint."""
    energies = [0.0] * 2001
    energies[1] = -1.0
    energies[4] = 0.002
    bad = m26.metrics(energies, 0.5)
    assert bad.net_kJ_mol == 0
    assert bad.peak_abs_kJ_mol == 1
    assert bad.peak_time_fs == 0.5
    assert not m26.refinement([bad] * 3)["peak_within_budget"]
    flat = m26.metrics([2.0] * 501, 2)
    with pytest.raises(ValueError, match="Unresolved"):
        m26.refinement([flat] * 3)
    with pytest.raises(ValueError, match="1 ps"):
        m26.metrics(energies[:-1], 0.5)
    with pytest.raises(ValueError, match="1 ps"):
        m26.metrics(energies, 1)
    with pytest.raises(ValueError, match="Nonfinite"):
        m26.metrics([math.nan] + energies[1:], 0.5)


def test_rows() -> None:
    """Reject missing samples, clock gaps, unit mixups and inconsistent energies."""
    unit = kp.kJ_per_mol
    u, k = m26.lattice_energy(), m26.KINETIC
    row = Thermo(0, 85 * kp.K, 0 * kp.Pa, u * unit, k * unit, (u + k) * unit)
    last = replace(row, step=1)
    assert m26.validate_rows([row, last], 1)[0] == (u, k, u + k)
    for wrong in (
        [row],
        [row, row],
        [row, replace(last, kinetic_energy=1 * kp.nm)],
        [row, replace(last, total_energy=(u + k + 1) * unit)],
        [
            replace(row, potential_energy=(u + 1) * unit, total_energy=(u + k + 1) * unit),
            last,
        ],
    ):
        with pytest.raises(ValueError):
            m26.validate_rows(wrong, 1)


def test_missing_provider_and_no_overwrite(tmp_path: Path) -> None:
    """Do not launch a partial comparison or overwrite an earlier result."""
    path = tmp_path / "missing"
    with (
        patch("shutil.which", return_value=None),
        patch.object(kp.Simulation, "run") as run,
    ):
        assert m26.main([str(path)]) == 2
        run.assert_not_called()
    report = path / "report.json"
    original = report.read_bytes()
    assert json.loads(original)["status"] == "UNVERIFIED"
    assert m26.main([str(path)]) == 2
    assert report.read_bytes() == original


def test_nonmonotonic_warning() -> None:
    """Surface an intermediate reversal even when the finest run beats the coarsest."""
    coarse = m26.metrics([0.0, 0.1] + [0.0] * 499, 2)
    result = m26.refinement(
        [coarse, replace(coarse, rms_kJ_mol=0.001), replace(coarse, rms_kJ_mol=0.002)]
    )
    assert result["finest_rms_below_coarsest"] and result["peak_within_budget"]
    assert result["warnings"] == ["RMS did not decrease from 1 to 0.5 fs (ratio 0.5)."]


def test_wrong_settings(tmp_path: Path) -> None:
    """Reject the wrong shift even before calling a native engine."""
    wrong = replace(
        m26.argon(2), potential=kp.LennardJones.for_substance("argon", shift=False)
    )
    with (
        patch.object(m26, "argon", return_value=wrong),
        patch.object(kp.Simulation, "run") as run,
    ):
        with pytest.raises(ValueError, match="preset"):
            m26._measure(tmp_path, {})
        run.assert_not_called()


def test_native_evidence(tmp_path: Path) -> None:
    """Recompute all nine metrics from the exported steps with the standard library."""
    if not shutil.which("gmx") or not shutil.which("lmp"):
        pytest.skip("Install GROMACS and LAMMPS for the M26 cross-check")
    pytest.importorskip("openmm")
    pytest.importorskip("MDAnalysis")
    path = tmp_path / "nve"
    assert m26.main([str(path)]) == 0
    data = json.loads((path / "report.json").read_bytes())
    assert data["status"] == "PASS"
    assert (
        data["runner_sha256"] == hashlib.sha256(Path(m26.__file__).read_bytes()).hexdigest()
    )
    for name in ("summary.csv", "energies.csv"):
        assert (
            data["csv_sha256"][name]
            == hashlib.sha256((path / name).read_bytes()).hexdigest()
        )
    with (path / "energies.csv").open() as stream:
        samples = list(csv.DictReader(stream))
    assert len(samples) == 10509
    with (path / "summary.csv").open() as stream:
        table = list(csv.DictReader(stream))
    assert len(table) == 9
    for name in ("LAMMPS", "OpenMM", "GROMACS"):
        engine = data["engines"][name]
        assert engine["peak_within_budget"] and engine["finest_rms_below_coarsest"]
        for run, dt in zip(engine["runs"], (2, 1, 0.5), strict=True):
            assert run["engine"] == name and run["dt_fs"] == dt
            records = [
                r for r in samples if r["engine"] == name and float(r["dt_fs"]) == dt
            ]
            assert [float(r["time_fs"]) for r in records] == [
                i * dt for i in range(int(1000 / dt) + 1)
            ]
            values = [float(r["E_kJ_mol"]) for r in records]
            assert values[-1] - values[0] == run["net_kJ_mol"]
            peak = max(abs(e - values[0]) for e in values)
            assert peak == run["peak_abs_kJ_mol"]
            assert peak <= 0.001 * m26.KINETIC
            common = [float(r["E_kJ_mol"]) for r in records if float(r["time_fs"]) % 2 == 0]
            assert len(common) == 501
            rms = statistics.pstdev(common)
            assert rms == pytest.approx(run["rms_kJ_mol"], abs=1e-12)
            slope = statistics.linear_regression(
                [i / 500 for i in range(501)], common
            ).slope
            assert slope == pytest.approx(run["slope_kJ_mol_ps"], abs=1e-12)
            (entry,) = [r for r in table if r["engine"] == name and float(r["dt_fs"]) == dt]
            assert float(entry["rms_kJ_mol"]) == run["rms_kJ_mol"]
            for filename, digest in run["inputs_sha256"].items():
                assert (
                    hashlib.sha256(
                        (path / run["directory"] / filename).read_bytes()
                    ).hexdigest()
                    == digest
                )
    folder = path / "GROMACS-1fs"
    (folder / "run.mdp").write_text("nsteps = 1")
    with pytest.raises(ValueError, match="artifact mismatch"):
        m26._evidence(folder, "GROMACS", initial_state(m26.argon(1), 1000))
