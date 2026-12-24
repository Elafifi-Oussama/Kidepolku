"""Known-answer distributions and protocol failures for the M27 benchmark."""

import hashlib
import json
import math
import random
import shutil
import statistics
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import m26
import m27
import pytest

import kidepolku as kp


def _sample(step: int, temperature: float) -> m27.Sample:
    return m27.Sample(step, 645 * 0.00831446261815324 * temperature / 2, temperature)


def _control() -> dict[int, list[m27.Sample]]:
    # Match the empirical distributions of the halves by construction.
    stats = pytest.importorskip("scipy.stats")
    points = stats.chi2.ppf([(i + 0.5) / 240 for i in range(240)], 645) * 85 / 645
    records = {}
    for seed, delta in zip(m27.SEEDS, (-0.2, -0.1, 0, 0.1, 0.2), strict=True):
        rng = random.Random(seed)
        half = [float(x) + delta for x in points]
        values = [150.0] * 161 + rng.sample(half, 240) + rng.sample(half, 240)
        records[seed] = [
            _sample(step, x) for step, x in zip(m27.CLOCK, values, strict=True)
        ]
    return records


def test_canonical_control() -> None:
    """Check the fixed discard, distribution, equal-seed SEM and four-df interval."""
    data = m27.analyse("GROMACS", _control())
    assert data["status"] == "PASS"
    assert data["mean_K"] == pytest.approx(85, abs=0.005)
    assert data["sd_K"] == pytest.approx(85 * math.sqrt(2 / 645), rel=0.01)
    assert data["cdf_distance"] < 0.01
    sem = math.sqrt(0.1 / 4 / 5)
    assert data["replica_sem_K"] == pytest.approx(sem, abs=1e-12)
    lo, hi = data["interval_95_K"]
    assert hi - lo == pytest.approx(2 * 2.776445105 * sem, abs=1e-9)
    assert all(
        20 <= r["temperature_K"]["effective_samples"] <= 480 for r in data["replicas"]
    )


def test_wrong_shape_at_correct_moments() -> None:
    """Two temperatures with the correct mean and variance still fail the CDF check."""
    pytest.importorskip("scipy.stats")
    delta = 85 * math.sqrt(2 / 645)
    data = m27.shape([85 - delta, 85 + delta] * 250)
    assert m27._screens(data) == {"mean": True, "spread": True, "shape": False}
    assert data["cdf_distance"] > 0.3
    assert not m27._screens(m27.shape([85] * 20))["spread"]


def test_independent_gamma() -> None:
    """Generate an independent gamma sample and check both empirical jump limits."""
    stats = pytest.importorskip("scipy.stats")
    rng = random.Random(137)
    temps = [rng.gammavariate(645 / 2, 170 / 645) for _ in range(5000)]
    metrics = m27.shape(temps)
    assert all(m27._screens(metrics).values())
    independent = stats.kstest(temps, "gamma", args=(645 / 2, 0, 170 / 645)).statistic
    assert metrics["cdf_distance"] == pytest.approx(independent, abs=1e-12)
    assert not m27._screens(m27.shape([x + 4 for x in temps]))["mean"]


def test_drift_keeps_every_seed() -> None:
    """A planted jump triggers review without changing the observation window."""
    data = _control()
    seed = m27.SEEDS[-1]
    data[seed] = [
        _sample(row.step, row.temperature + (3 if row.step > 10000 else -3))
        for row in data[seed]
    ]
    with pytest.warns(RuntimeWarning, match="Possible drift"):
        result = m27.analyse("LAMMPS", data)
    assert result["status"] == "REVIEW"
    assert len(result["replicas"]) == 5
    assert result["replicas"][-1]["temperature_K"]["drift"]
    assert result["interval_95_K"] is None
    assert result["warnings"]


def test_translation_and_kinetic_scale() -> None:
    """Remove only common translation and retain the known internal kinetic energy."""
    v = [[1, 0, 0], [-1, 0, 0]] + [[0, 0, 0]] * 214
    assert m27.internal_kinetic(v) == 39.948
    assert m27.internal_kinetic([[a + 3, b - 4, c + 2] for a, b, c in v]) == 39.948
    assert m27.internal_kinetic([[2, 3, 4]] * 216) == 0
    assert _sample(0, 85).kinetic == pytest.approx(227.92020652012567, abs=1e-12)
    with pytest.raises(ValueError):
        m27.internal_kinetic(v[:-1])
    with pytest.raises(ValueError):
        m27.internal_kinetic([[math.inf, 1, 1]] * 216)


def test_malformed_trace_and_duplicate_history() -> None:
    """Reject gaps, duplicate data, nonfinite energy, wrong native T or degrees of freedom."""
    rows = [_sample(i, 85 + i / 100000) for i in m27.CLOCK]
    with pytest.raises(ValueError, match="five distinct"):
        m27.analyse("LAMMPS", {42: rows})
    with pytest.raises(ValueError, match="Duplicate"):
        m27.analyse("LAMMPS", dict.fromkeys(m27.SEEDS, rows))
    with pytest.raises(ValueError, match="Missing"):
        m27._values(rows[:-1], True)
    for wrong in (
        replace(rows[0], step=25),
        replace(rows[0], kinetic=math.nan),
        replace(rows[0], kinetic=0),
        replace(rows[0], native=85 * 645 / 648),
        replace(rows[0], native=None),
        replace(rows[0], native=math.inf),
    ):
        with pytest.raises(ValueError):
            m27._values([wrong, *rows[1:]], True)


def test_unavailable_and_preserve(tmp_path: Path) -> None:
    """Do not substitute engines or overwrite a previous result."""
    path = tmp_path / "missing"
    with patch("shutil.which", return_value=None), patch.object(m27, "_measure") as run:
        assert m27.main([str(path)]) == 2
        run.assert_not_called()
    original = (path / "report.json").read_bytes()
    assert json.loads(original)["status"] == "UNVERIFIED"
    assert m27.main([str(path)]) == 2
    assert (path / "report.json").read_bytes() == original
    assert not m27.bath(42).check(kp.OpenMM()).ok


def test_wrong_argon_model() -> None:
    """Refuse a modified LJ model before any integration."""
    changed = replace(
        m26.argon(2),
        potential=kp.LennardJones.for_substance("argon", epsilon=1.1 * kp.kJ_per_mol),
    )
    with (
        patch.object(m26, "argon", return_value=changed),
        pytest.raises(ValueError, match="frozen"),
    ):
        m27.bath(42)


def test_hash_refusals(tmp_path: Path) -> None:
    """Require the declared inputs and detect modifications."""
    item = tmp_path / "deck"
    item.write_bytes(b"controls")
    hashes = {"deck": hashlib.sha256(item.read_bytes()).hexdigest()}
    with pytest.raises(ValueError, match="Incomplete"):
        m27._verify_files(tmp_path, hashes, ["other"])
    item.write_bytes(b"altered")
    with pytest.raises(ValueError, match="mismatch"):
        m27._verify_files(tmp_path, hashes, ["deck"])


@pytest.mark.parametrize("engine", ["LAMMPS", "GROMACS", "OpenMM"])
def test_real_thermostat(engine: str, tmp_path: Path) -> None:
    """Integrate the full fixed protocol once per available provider and inspect its files."""
    exe = {"LAMMPS": "lmp", "GROMACS": "gmx"}
    folder = tmp_path / engine
    if engine == "OpenMM":
        pytest.importorskip("openmm")
        with pytest.warns(RuntimeWarning, match="Too few data"):
            rows, evidence = m27._reference(42, folder)
        assert evidence["noise_seed"] == 10042 and evidence["implementation"] == "CPU"
        np = pytest.importorskip("numpy")
        raw = folder / "velocities_nm_ps.npy"
        assert (
            hashlib.sha256(raw.read_bytes()).hexdigest()
            == evidence["velocities_nm_ps_sha256"]
        )
        velocities = np.load(raw, allow_pickle=False)
        assert velocities.shape == (641, 216, 3)
        # Independent kinetic identity using total energy of motion minus translation.
        total = (velocities**2).sum(axis=(1, 2))
        translation = (velocities.sum(axis=1) ** 2).sum(axis=1) / 216
        kinetic = 39.948 * (total - translation) / 2
        assert kinetic.tolist() == pytest.approx([r.kinetic for r in rows], abs=1e-10)
    else:
        if not shutil.which(exe[engine]):
            pytest.skip(f"Install {engine} to exercise this route")
        rows, evidence = m27._native(engine, 42, folder)
    values = m27._values(rows, native=engine != "OpenMM")
    assert len(rows) == 641 and len(values) == 480
    assert values[0] == rows[161].temperature and rows[161].step == 4025
    assert statistics.pstdev(values) > 0
    for f, digest in evidence["inputs_sha256"].items():
        assert hashlib.sha256((folder / f).read_bytes()).hexdigest() == digest


def test_end_to_end_evidence_on_control(tmp_path: Path) -> None:
    """Verify all histories and hashes with synthetic data, including an alerted seed."""
    traces = _control()

    def adapter(
        name: str, seed: int, folder: Path
    ) -> tuple[list[m27.Sample], dict[str, str]]:
        return traces[seed], {"version": "synthetic"}

    def reference(seed: int, folder: Path) -> tuple[list[m27.Sample], dict[str, str]]:
        rows = [replace(r, native=None) for r in traces[seed]]
        if seed == 42:
            rows = [
                replace(r, kinetic=r.kinetic * (1.04 if r.step > 10000 else 0.96))
                for r in rows
            ]
        return rows, {"version": "synthetic"}

    folder = tmp_path / "control"
    with (
        patch.object(m27, "_providers", return_value={}),
        patch.object(m27, "_native", side_effect=adapter),
        patch.object(m27, "_reference", side_effect=reference),
        pytest.warns(RuntimeWarning, match="Possible drift"),
    ):
        assert m27.main([str(folder)]) == 3
    d = json.loads((folder / "report.json").read_bytes())
    assert d["status"] == "REVIEW"
    assert d["routes"]["OpenMM"]["interval_95_K"] is None
    assert d["routes"]["LAMMPS"]["status"] == "PASS"
    assert d["routes"]["GROMACS"]["status"] == "PASS"
    assert len((folder / "samples.csv").read_text().splitlines()) == 9616
    for name in ("samples.csv", "summary.csv"):
        assert (
            d["csv_sha256"][name]
            == hashlib.sha256((folder / name).read_bytes()).hexdigest()
        )
