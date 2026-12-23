"""A native single-rank restart with independent manifest tampering controls."""

import hashlib
import json
import shutil
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import (
    GROMACS,
    NVE,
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
from kidepolku._continuation import NVECheckpoint


def argon() -> Simulation:
    atom = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
    return Simulation(
        System.from_atoms([atom] * 216, Box.cubic(2.2 * nm)).on_grid((6, 6, 6)),
        NVE(initial_temperature=85 * K, shared_velocities=True),
        1 * fs,
        42,
        LennardJones.for_substance("argon"),
    )


@pytest.fixture
def checkpoint(tmp_path: Path) -> NVECheckpoint:
    if not shutil.which("gmx"):
        pytest.skip("Requires GROMACS")
    return GROMACS(directory=tmp_path / "pause").pause_nve(argon(), 40, after=20)


def test_restart(checkpoint: NVECheckpoint, tmp_path: Path) -> None:
    saved = (checkpoint.directory / "run.cpt").read_bytes()
    with pytest.warns(RuntimeWarning, match="Too few"):
        run = checkpoint.resume(argon(), backend=GROMACS(directory=tmp_path / "continued"))
    assert saved == (checkpoint.directory / "run.cpt").read_bytes()
    info = json.loads((run.directory / "provenance.json").read_text())
    assert info["parent_sha256"] == checkpoint.manifest_sha256
    assert info["checkpoint_sha256"] == hashlib.sha256(saved).hexdigest()
    assert info["continued_from_step"] == 20
    assert "continuing from step 20" in (run.directory / "mdrun.txt").read_text()
    assert len((run.directory / "thermo.csv").read_text().splitlines()) == 42


@pytest.mark.parametrize(
    "name", ["run.cpt", "run.trr", "run.tpr", "system.top", "provenance.json"]
)
def test_damage(checkpoint: NVECheckpoint, tmp_path: Path, name: str) -> None:
    path = checkpoint.directory / name
    path.write_bytes(path.read_bytes() + b"x")
    with (
        patch("kidepolku._continuation._call") as call,
        pytest.raises(ValueError, match="Changed"),
    ):
        checkpoint.resume(argon(), backend=GROMACS(directory=tmp_path / "continue"))
    call.assert_not_called()


def test_incompatible(checkpoint: NVECheckpoint, tmp_path: Path) -> None:
    target = GROMACS(directory=tmp_path / "continue")
    with (
        patch(
            "kidepolku._continuation._identity",
            return_value=(Path("gmx"), "other", "wrong"),
        ),
        pytest.raises(ValueError, match="build"),
    ):
        checkpoint.resume(argon(), backend=target)
    changed = replace(
        argon(), ensemble=NVE(initial_temperature=80 * K, shared_velocities=True)
    )
    with pytest.raises(ValueError, match="identity"):
        checkpoint.resume(changed, backend=target)
    with pytest.raises(ValueError, match="identity"):
        checkpoint.resume(replace(argon(), min_distance=0.11 * nm), backend=target)
    assert not (tmp_path / "continue").exists()


def test_wrong_boundary() -> None:
    with pytest.raises(ValueError, match="20"):
        GROMACS().pause_nve(argon(), 40, after=21)
    with pytest.raises(ValueError, match="40"):
        GROMACS().pause_nve(argon(), 41, after=20)


def test_seam(checkpoint: NVECheckpoint, tmp_path: Path) -> None:
    trr = pytest.importorskip("MDAnalysis.coordinates.TRR")
    with pytest.warns(RuntimeWarning, match="Too few"):
        whole = argon().run(40, backend=GROMACS(directory=tmp_path / "whole"))
        split = checkpoint.resume(argon(), backend=GROMACS(directory=tmp_path / "split"))
    report = checkpoint.check_continuity(continuous=whole, continued=split)
    assert report.steps == tuple(range(41))
    print(report)
    with (
        trr.TRRReader(str(whole.trajectory), convert_units=False) as one,
        trr.TRRReader(str(split.trajectory), convert_units=False) as two,
    ):
        for i, (a, b) in enumerate(zip(one, two, strict=True)):
            assert i == a.data["step"] == b.data["step"]
            assert a.time == pytest.approx(0.001 * i, abs=1e-7)
            assert b.time == pytest.approx(0.001 * i, abs=1e-7)
            assert abs(a.positions - b.positions).max() <= 1e-6
            assert abs(a.velocities - b.velocities).max() <= 1e-6
            assert abs(a.forces - b.forces).max() <= 1e-3
        assert i == 40
    with pytest.raises(ValueError, match="Wrong"):
        checkpoint.check_continuity(continuous=split, continued=split)
    # Rehash the planted error so it reaches the independent time check.
    path = split.directory / "energy.xvg"
    lines = path.read_text().splitlines()
    seam = next(i for i, row in enumerate(lines) if row.strip().startswith("0.020000 "))
    lines.insert(seam, lines[seam])
    path.write_text("\n".join(lines) + "\n")
    manifest = split.directory / "provenance.json"
    data = json.loads(manifest.read_text())
    data["sha256"]["energy.xvg"] = hashlib.sha256(path.read_bytes()).hexdigest()
    manifest.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="time at step 21"):
        checkpoint.check_continuity(continuous=whole, continued=split)
