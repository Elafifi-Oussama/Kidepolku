"""M30 controls. Synthetic logs exercise analysis without running a simulator."""

import hashlib
import json
import math
import statistics
from dataclasses import replace
from pathlib import Path
from random import Random

import pytest

from kidepolku import (
    LAMMPS,
    NVE,
    NVT,
    Atom,
    Box,
    K,
    LennardJones,
    MPa,
    Replica,
    ReplicaResult,
    Simulation,
    System,
    UnitError,
    bar,
    combine_replicas,
    e,
    fs,
    g_per_mol,
    nm,
)
from kidepolku._replica_stats import estimate, t95


def _rehash(root: Path) -> None:
    record = root / "provenance.json"
    data = json.loads(record.read_text())
    for name in ("in.lammps", "system.data", "log.lammps", "trajectory.dump", "screen.txt"):
        data["files_sha256"][name] = hashlib.sha256((root / name).read_bytes()).hexdigest()
    record.write_text(json.dumps(data))


def _synthetic(
    root: Path,
    seed: int,
    mean: float,
    *,
    steps: int = 400,
    temperature: int = 85,
    dt: int = 2,
    length: float = 2.2,
    nve: bool = False,
) -> Replica:
    atom = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
    system = System.from_atoms([atom] * 8, Box.cubic(length * nm)).on_grid((2, 2, 2))
    sim = Simulation(
        system,
        NVE(initial_temperature=temperature * K) if nve else NVT(temperature * K),
        dt * fs,
        seed,
        LennardJones.for_substance("argon"),
    )
    LAMMPS(directory=root, thermo_every=1).prepare(sim, steps)
    record = root / "provenance.json"
    data = json.loads(record.read_text())
    data.update(
        mode="local-execution",
        engine_version="LAMMPS (synthetic test)",
        finished_at=data["created_at"],
    )
    record.write_text(json.dumps(data))
    lines = [
        data["engine_version"],
        (root / "in.lammps").read_text(),
        "Step Temp Press PotEng KinEng TotEng",
    ]
    for i in range(steps + 1):
        # Both every row and every second row have exactly the requested mean.
        offset = 0 if i == steps else (1 if i % 4 < 2 else -1)
        p = (mean + offset) * 1e6 / 101325
        lines.append(f"{i} {temperature + offset} {p:.17g} -10 1 -9")
    lines.append("Loop time of 1")
    (root / "log.lammps").write_text("\n".join(lines))
    for name in ("trajectory.dump", "screen.txt"):
        (root / name).write_text(f"Synthetic {name} seed {seed}")
    _rehash(root)
    return Replica(root, "pressure", MPa)


def _group(root: Path, means: list[int]) -> list[Replica]:
    return [_synthetic(root / str(i), i, x) for i, x in enumerate(means, 1)]


def test_five_means_and_recheck(tmp_path: Path) -> None:
    replicas = _group(tmp_path, [8, 9, 10, 11, 12])
    with pytest.warns(RuntimeWarning, match="Few replicas"):
        result = combine_replicas(replicas)
    assert [r.summary.mean.value for r in result.replicas] == [8, 9, 10, 11, 12]
    assert result.mean == 10 * MPa and result.sem == math.sqrt(0.5) * MPa
    assert result.outliers == ()
    assert all(v.unit == MPa for v in (*result.interval95, result.typical_within_sem))
    assert result.typical_within_sem.value == statistics.median(
        r.summary.corrected_sem.value for r in result.replicas
    )
    assert [v.value for v in result.interval95] == pytest.approx(
        [8.036756838522445, 11.963243161477555], abs=1e-12, rel=0
    )
    manifest = result.export_provenance(tmp_path / "study.json")
    assert str(tmp_path) not in manifest.read_text()
    stored = json.loads(manifest.read_text())
    assert len({r["protocol_sha256"] for r in stored["replicas"]}) == 1
    assert stored["replicas"][0]["diagnostics"]["window"]["mean"] == 8
    assert len(stored["replicas"][0]["values"]) == 401
    assert len(stored["replicas"][0]["files_sha256"]) == 6
    directories = [r.directory for r in replicas]
    with pytest.warns(RuntimeWarning):
        assert ReplicaResult.recheck(manifest, directories) == result
    stored["replicas"][0]["values"][1] += 1
    manifest.write_text(json.dumps(stored))
    with pytest.warns(RuntimeWarning), pytest.raises(ValueError, match="manifest differs"):
        ReplicaResult.recheck(manifest, directories)
    (tmp_path / "1" / "log.lammps").write_text("changed")
    with pytest.raises(ValueError, match="file hashes"):
        ReplicaResult.recheck(manifest, directories)


def test_unequal_sample_counts(tmp_path: Path) -> None:
    a, b = _group(tmp_path, [8, 12])
    with pytest.warns(RuntimeWarning, match="fragile"):
        result = combine_replicas([a, replace(b, keep_every=2)])
    assert [len(r.values) for r in result.replicas] == [401, 201]
    pooled = statistics.fmean(q.value for r in result.replicas for q in r.values)
    assert pooled == pytest.approx((401 * 8 + 201 * 12) / 602)
    assert result.mean == 10 * MPa and result.mean.value != pooled
    assert result.sem == 2 * MPa and result.outliers == ()
    assert result.replicas[1].summary.interval == 4 * fs
    assert result.provenance["df"] == 1
    with pytest.raises(ValueError, match="endpoints"):
        combine_replicas([a, replace(b, keep_every=3)])


def test_outlier_and_explicit_exclusion(tmp_path: Path) -> None:
    replicas = _group(tmp_path, [8, 9, 10, 11, 40])
    with pytest.warns(RuntimeWarning, match="Outlier seed 5.*retained"):
        all_runs = combine_replicas(replicas)
    assert all_runs.mean == 15.6 * MPa
    assert all_runs.outliers == (5,)
    assert all_runs.distances_sem[5] == pytest.approx(30.5 / math.sqrt((5 / 3) * 1.25))
    reason = "Instrument fault independently confirmed"
    with pytest.warns(RuntimeWarning, match="explicitly excluded"):
        reviewed = combine_replicas(replicas, exclude={5: reason})
        path = reviewed.export_provenance(tmp_path / "review.json")
        assert ReplicaResult.recheck(path, [r.directory for r in replicas]) == reviewed
    assert reviewed.mean == 9.5 * MPa and reviewed.outliers == (5,)
    entry = json.loads(path.read_text())["replicas"][-1]
    assert entry["outlier"] and entry["exclusion_reason"] == reason
    assert entry["diagnostics"]["window"]["mean"] == 40
    for invalid in ({5: " "}, {6: "Unknown"}):
        with pytest.raises(ValueError, match="reason|submitted"):
            combine_replicas(replicas, exclude=invalid)
    with pytest.raises(ValueError, match="two"):
        combine_replicas(replicas[:2], exclude={2: reason})


def test_independence_checks(tmp_path: Path) -> None:
    a, b = _group(tmp_path, [8, 9])
    with pytest.raises(ValueError, match="two"):
        combine_replicas([a])
    duplicate = _synthetic(tmp_path / "same", 1, 15)
    with pytest.raises(ValueError, match="Duplicate seed"):
        combine_replicas([a, duplicate])
    same_series = _synthetic(tmp_path / "copy", 3, 8)
    with pytest.raises(ValueError, match="Duplicate output"):
        combine_replicas([a, same_series])
    (tmp_path / "2" / "trajectory.dump").write_bytes(
        (tmp_path / "1" / "trajectory.dump").read_bytes()
    )
    _rehash(tmp_path / "2")
    with pytest.raises(ValueError, match="Duplicate output"):
        combine_replicas([a, b], exclude={2: "does not bypass validation"})


def test_protocol(tmp_path: Path) -> None:
    a, b = _group(tmp_path, [8, 9])
    for changed in (
        _synthetic(tmp_path / "hot", 2, 9, temperature=86),
        _synthetic(tmp_path / "box", 2, 9, length=2.3),
        _synthetic(tmp_path / "shorter", 2, 9, steps=300),
        _synthetic(tmp_path / "dt", 2, 9, dt=1),
        _synthetic(tmp_path / "nve", 2, 9, nve=True),
        replace(b, unit=bar),
        replace(b, observable="temperature", unit=K),
        replace(b, start_step=4),
    ):
        with pytest.raises(ValueError, match="fingerprint"):
            combine_replicas([a, changed])
    with pytest.raises(UnitError):
        combine_replicas([a, replace(b, unit=K)])
    with pytest.raises(ValueError, match="observable"):
        replace(b, observable="volume")
    with pytest.raises(ValueError, match="missing|Missing"):
        combine_replicas([a, replace(b, directory=tmp_path / "missing")])


def test_gaps_and_mislabeled_seed(tmp_path: Path) -> None:
    a, b = _group(tmp_path, [8, 9])
    log = tmp_path / "2" / "log.lammps"
    lines = log.read_text().splitlines()
    log.write_text("\n".join(x for x in lines if not x.startswith("32 ")))
    _rehash(log.parent)
    with pytest.raises(ValueError, match="Gap"):
        combine_replicas([a, replace(b, start_step=100)])
    record = log.parent / "provenance.json"
    data = json.loads(record.read_text())
    data["seed"] = 77
    record.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="seed mismatch"):
        combine_replicas([a, b])


def test_student_coverage() -> None:
    # Independent Gaussian replica means. No filtering of suspected outliers.
    rng = Random(707)
    covered = 0
    for _ in range(10000):
        _, _, lo, hi = estimate([rng.gauss(10, 1) for _ in range(5)])
        covered += lo <= 10 <= hi
    assert covered / 10000 == pytest.approx(0.95, abs=0.01)


def test_independent_quantiles() -> None:
    reference = pytest.importorskip("scipy.stats")
    for df in (1, 2, 3, 4, 5, 9, 10, 30, 99, 1000):
        assert abs(t95(df) - reference.t.ppf(0.975, df)) < 1e-9


def test_changed_pair_command(tmp_path: Path) -> None:
    replicas = _group(tmp_path, [8, 9])
    log = tmp_path / "2" / "log.lammps"
    log.write_text(log.read_text().replace("pair_coeff 1 1", "pair_coeff 1 2"))
    _rehash(log.parent)
    with pytest.raises(ValueError, match="echo"):
        combine_replicas(replicas)
