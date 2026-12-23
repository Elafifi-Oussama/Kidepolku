import hashlib
import json
import shutil
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import pytest

from kidepolku import (
    LAMMPS,
    NVE,
    NVT,
    Atom,
    Box,
    Experiment,
    K,
    LennardJones,
    Provenance,
    Simulation,
    System,
    e,
    fs,
    g_per_mol,
    kJ_per_mol,
    nm,
)

requires_lmp = pytest.mark.skipif(
    shutil.which("lmp") is None, reason="Optional local lmp not installed"
)


def argon(count: int = 3) -> Simulation:
    atom = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
    system = System.from_atoms([atom] * count**3, Box.cubic(2 * nm)).on_grid((count,) * 3)
    return Simulation(
        system,
        NVT(85 * K),
        2 * fs,
        42,
        LennardJones(0.996 * kJ_per_mol, 0.3405 * nm, 0.85125 * nm, shift=True),
    )


def test_prepare_missing_engine(tmp_path: Path) -> None:
    sim = argon()
    missing = LAMMPS(executable="missing-lmp-kidepolku", directory=tmp_path)
    with pytest.raises(FileNotFoundError, match="Install LAMMPS"):
        sim.run(20, missing)
    plan = json.loads((tmp_path / "provenance.json").read_text())
    assert (
        plan["mode"] == "dry-run"
        and plan["inputs"]["molecules"][0]["atoms"][0]["mass_g_per_mol"] == 39.948
    )
    assert (
        plan["inputs"]["potential"]["cutoff_nm"] == 0.85125
        and plan["backend"]["damping_fs"] == 200
    )
    assert set(plan["files_sha256"]) == {"system.data", "in.lammps"}
    with pytest.raises(FileExistsError, match="empty"):
        missing.prepare(sim, 20)
    other = replace(missing, directory=tmp_path / "safe").prepare(sim, 20)
    assert other.hashes == plan["files_sha256"]
    assert not (tmp_path / "log.lammps").exists()


def test_failed_engine(tmp_path: Path) -> None:
    # Python rejects LAMMPS flags. This exercises the nonzero exit path only.
    with pytest.raises(RuntimeError, match="screen.txt"):
        argon().run(10, LAMMPS(sys.executable, directory=tmp_path))
    assert json.loads((tmp_path / "provenance.json").read_text())["mode"] == "dry-run"


def test_example_dry(tmp_path: Path) -> None:
    example = Path(__file__).parents[1] / "examples/lennard_jones_lammps.py"
    subprocess.run(
        [
            sys.executable,
            str(example),
            "--dry-run",
            "--executable",
            "absent",
            "--output",
            str(tmp_path),
        ],
        check=True,
    )
    assert "216 atoms" in (tmp_path / "system.data").read_text()
    assert "run 20000" in (tmp_path / "in.lammps").read_text()


@requires_lmp
@pytest.mark.parametrize(
    "x,u,f",
    [
        (1.0, 0.0, 24.0),
        (2 ** (1 / 6), -1.0, 0.0),
        (2.0, -63 / 1024, -93 / 512),
        (2.5, 0.0, 0.0),
    ],
)
@pytest.mark.parametrize("shift", [False, True])
def test_real_pair(x: float, u: float, f: float, shift: bool, tmp_path: Path) -> None:
    lj = LennardJones(0.996 * kJ_per_mol, 0.3405 * nm, 0.85125 * nm, shift=shift)
    distance = x * lj.sigma
    atoms = [
        Atom("Ar", (pos, 1 * nm, 1 * nm), 0 * e, 39.948 * g_per_mol)
        for pos in (0 * nm, distance)
    ]
    sim = Simulation(
        System.from_atoms(atoms, Box.cubic(3 * nm)),
        NVE(initial_temperature=85 * K),
        2 * fs,
        42,
        lj,
    )
    with pytest.warns(RuntimeWarning, match="Too few"):
        run = sim.run(1, LAMMPS(directory=tmp_path, forces=True))
    energy = run.thermo[0].potential_energy.to(kJ_per_mol).value
    forces = run.trajectory[0].forces
    assert forces and forces[0][0].value == pytest.approx(-forces[1][0].value, abs=1e-10)
    force = forces[1][0].to(kJ_per_mol / nm).value
    offset = 0.016316891136 if shift and x < 2.5 else 0
    assert energy == pytest.approx(0.996 * (u + offset), abs=1e-10)
    assert force == pytest.approx(f * 0.996 / 0.3405, abs=1e-10)
    assert energy == pytest.approx(lj.pair_energy(distance).value, abs=1e-10)
    assert force == pytest.approx(lj.pair_force(distance).value, abs=1e-10)
    print(f"shift={shift} r/sigma={x:.12g} U={energy:.12g} F={force:.12g}")


@requires_lmp
def test_real_evidence(tmp_path: Path) -> None:
    sim = argon(5)
    run = sim.run(
        1000,
        LAMMPS(
            directory=tmp_path, velocities=True, forces=True, block_size=10, dump_every=100
        ),
    )
    assert len(run.trajectory) == 11 and len(run.thermo) == 101
    assert run.trajectory[-1].velocities and run.trajectory[-1].forces
    assert all(r.uncertainty is not None for r in run.results)
    assert run.sampling.samples == 80 and run.sampling.complete_blocks == 8
    exp = Experiment("T?", "Finite T.", sim, run=run)
    exp.add_result(run.temperature)
    exp.add_claim("Temperature recorded.", [run.temperature])
    assert exp.check().ok
    draft = exp.to_paper_draft()
    assert "Local simulation" in draft and "has not run" not in draft
    record = json.loads(exp.export_provenance(tmp_path / "study.json", run).read_text())
    assert record["research"]["draft_sha256"] == hashlib.sha256(draft.encode()).hexdigest()
    assert record["research"]["results"][0]["observable"] == "Temperature"
    assert record["mode"] == "local-execution" and record["engine_version"].startswith(
        "LAMMPS"
    )
    assert record["observables"]["Pressure"]["unit"] == "Pa"
    assert record["files_sha256"].keys() == {
        "in.lammps",
        "system.data",
        "log.lammps",
        "screen.txt",
        "trajectory.dump",
    }
    for name, digest in record["files_sha256"].items():
        assert hashlib.sha256((tmp_path / name).read_bytes()).hexdigest() == digest
    with pytest.raises(ValueError, match="same run"):
        Provenance(sim.run(1), exp).as_dict()
    exp.add_result(replace(run.pressure))
    assert "run.evidence" in str(exp.check())
    with pytest.raises(ValueError, match="research errors"):
        exp.export_provenance(tmp_path / "study.json", run)


@requires_lmp
def test_short_nve_energy(tmp_path: Path) -> None:
    sim = replace(argon(5), ensemble=NVE(initial_temperature=85 * K))
    run = sim.run(1000, LAMMPS(directory=tmp_path, block_size=10))
    start = run.thermo[0].total_energy
    largest = max(abs(r.total_energy - start) for r in run.thermo)
    # Regression check for this fixture only. It cannot certify integrator accuracy.
    assert 0 < largest.value / abs(start.value) < 1e-3
    assert run.thermo[0].temperature.value == pytest.approx(85)
    assert (tmp_path / "in.lammps").read_text().count("all nve") == 1
    assert json.loads((tmp_path / "provenance.json").read_text())["inputs"]["ensemble"] == {
        "name": "NVE",
        "initial_temperature_K": 85,
    }


@requires_lmp
def test_bound_stage_evidence(tmp_path: Path) -> None:
    sim = argon(5)
    run = sim.run(1000, LAMMPS(directory=tmp_path / "a", block_size=10))
    other = sim.run(1000, LAMMPS(directory=tmp_path / "b", block_size=10))
    exp = Experiment("Pressure?", "Finite.", sim, run=run)
    path = tmp_path / "binding.json"
    original = run.directory / "provenance.json"
    raw = original.read_bytes()
    with pytest.raises(ValueError, match="registered"):
        exp.export_evidence(run.pressure, path, stage="NVT")
    exp.add_result(run.temperature)
    exp.add_result(run.pressure)
    exp.add_claim("Recorded pressure.", [run.pressure])
    for foreign in (other.pressure, replace(run.pressure)):
        with pytest.raises(ValueError, match="registered"):
            exp.export_evidence(foreign, path, stage="NVT")
    with pytest.raises(ValueError, match="Stage"):
        exp.export_evidence(run.pressure, path, stage="NVE")
    assert not path.exists()
    record = json.loads(exp.export_evidence(run.pressure, path, stage="NVT").read_text())
    assert record["registered_id"] == "R2" and record["research"]["claims"][0][
        "evidence"
    ] == ["R2"]
    assert run.pressure.uncertainty is not None
    assert record["estimate"]["standard_error"] == run.pressure.uncertainty.value
    assert record["stage"] == "NVT" and record["steps"] == [0, 1000]
    assert record["run_sha256"] == hashlib.sha256(raw).hexdigest()
    assert (
        record["trajectory_sha256"]
        == hashlib.sha256((run.directory / "trajectory.dump").read_bytes()).hexdigest()
    )
    assert record["thermo_sha256"] == run.hashes["log.lammps"]
    for target in (original, path):
        with pytest.raises(FileExistsError):
            exp.export_evidence(run.pressure, target, stage="NVT")
    assert original.read_bytes() == raw
    original.write_bytes((other.directory / "provenance.json").read_bytes())
    with pytest.raises(ValueError, match="Original run"):
        exp.export_evidence(run.pressure, tmp_path / "bad", stage="NVT")
    original.write_bytes(raw)
    with (run.directory / "trajectory.dump").open("ab") as stream:
        stream.write(b"x")
    with pytest.raises(ValueError, match="Changed source"):
        exp.export_evidence(run.pressure, tmp_path / "bad", stage="NVT")
    assert not (tmp_path / "bad").exists()
