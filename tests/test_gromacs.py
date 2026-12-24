"""Exercise the local GROMACS file boundary without an installed executable."""

import hashlib
import json
import subprocess
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import (
    GROMACS,
    NVE,
    NVT,
    Atom,
    Box,
    K,
    LennardJones,
    Pa,
    Simulation,
    System,
    e,
    fs,
    g_per_mol,
    kJ_per_mol,
    nm,
)
from kidepolku.gromacs import _read_xvg

# Synthetic two-site parser fixture. T = 2 KE / (3 R) for a zero-momentum pair.
XVG = """# Synthetic
@    xaxis  label "Time (ps)"
@    yaxis  label "(kJ/mol), (K), (bar)"
@ s0 legend "Potential"
@ s1 legend "Kinetic En."
@ s2 legend "Total Energy"
@ s3 legend "Temperature"
@ s4 legend "Pressure"
0.000000 0 1.060093983815 1.060093983815 85 1
0.002000 -1 1.060093983815 0.060093983815 85 -2.5
"""


def pair() -> Simulation:
    atoms = [
        Atom("Ar", (x * nm, 1 * nm, 1 * nm), 0 * e, 39.948 * g_per_mol)
        for x in (0.25, 0.65)
    ]
    return Simulation(
        System.from_atoms(atoms, Box.cubic(2 * nm)),
        NVE(initial_temperature=85 * K, shared_velocities=True),
        2 * fs,
        42,
        LennardJones.for_substance("argon"),
    )


def test_deterministic_native_deck_and_missing_engine(tmp_path: Path) -> None:
    sim = pair()
    engine = GROMACS("not-installed-kidepolku-gmx", directory=tmp_path / "run")
    with pytest.raises(FileNotFoundError, match="Install GROMACS"):
        sim.run(steps=123, backend=engine)
    with pytest.raises(FileExistsError):
        engine.prepare(sim, 123)
    plan = replace(engine, directory=tmp_path / "plan").prepare(sim, 123)
    for name in ("run.mdp", "system.top", "system.gro"):
        assert (plan / name).read_bytes() == (tmp_path / "run" / name).read_bytes()
    top = (plan / "system.top").read_text()
    assert "1 2 no" in top and "X 39.948 0 A 0.3405 0.996" in top and top.endswith("LJ 2\n")
    lines = (plan / "system.gro").read_text().splitlines()
    assert lines[1] == "2" and lines[-1].split() == ["2.0"] * 3
    assert len(lines[2]) == len(lines[3]) == 20 + 6 * 15
    a, b = ([float(x) for x in line[20:].split()] for line in lines[2:4])
    assert a[:3] == [0.25, 1, 1] and b[:3] == [0.65, 1, 1]
    assert a[3:] == [-v for v in b[3:]]
    assert 39.948 * sum(x * x for x in a[3:]) == pytest.approx(1.060093983815, abs=1e-9)
    mdp = dict(line.split(" = ") for line in (plan / "run.mdp").read_text().splitlines())
    assert mdp["dt"] == "0.002" and mdp["integrator"] == "md-vv"
    assert mdp["comm-mode"] == "Linear" and mdp["nstcomm"] == "124"
    assert mdp["rvdw"] == mdp["rlist"] == "0.85125"
    assert mdp["vdw-modifier"] == "Potential-shift"
    assert mdp["DispCorr"] == mdp["tcoupl"] == mdp["pcoupl"] == mdp["gen-vel"] == "no"


def test_invalid_ensemble_never_reaches_grompp(tmp_path: Path) -> None:
    sim = replace(pair(), ensemble=NVT(85 * K))
    with patch("kidepolku.gromacs.subprocess.run") as process:
        with pytest.raises(ValueError):
            sim.run(steps=10, backend=GROMACS(directory=tmp_path))
        process.assert_not_called()
    assert not list(tmp_path.iterdir())


def test_grompp_failure_keeps_logs(tmp_path: Path) -> None:
    with (
        patch("kidepolku.gromacs.shutil.which", return_value="gmx"),
        patch(
            "kidepolku.gromacs.subprocess.run",
            return_value=subprocess.CompletedProcess(["gmx"], 1),
        ) as process,
        pytest.raises(RuntimeError, match="grompp.txt"),
    ):
        pair().run(steps=1, backend=GROMACS(directory=tmp_path))
    process.assert_called_once()
    assert (tmp_path / "grompp.txt").exists()
    assert not (tmp_path / "provenance.json").exists()


def test_static_force_record_matches_zero_step_deck(tmp_path: Path) -> None:
    def static_output(*args: object) -> None:
        (tmp_path / "energy.xvg").write_text(XVG.rsplit("0.002000", 1)[0])

    with (
        patch("kidepolku.gromacs._call", side_effect=static_output),
        patch("importlib.metadata.version", return_value="mock"),
        patch("importlib.import_module") as reader,
    ):
        trr = reader.return_value.TRRReader.return_value.__enter__.return_value
        trr.__len__.return_value = 1
        frame = trr.__getitem__.return_value
        frame.time, frame.data, frame.has_forces = 0, {"step": 0}, True
        frame.positions.tolist.return_value = [[0.25, 1, 1], [0.65, 1, 1]]
        frame.forces.tolist.return_value = [[1, 0, 0], [-1, 0, 0]]
        GROMACS(directory=tmp_path).energy_forces(pair())
    assert "nsteps = 0" in (tmp_path / "run.mdp").read_text().splitlines()
    assert json.loads((tmp_path / "provenance.json").read_bytes())["steps"] == 0


def test_mocked_local_run(tmp_path: Path) -> None:
    def engine(
        cmd: list[str], *, cwd: Path, input: str, **kwargs: object
    ) -> subprocess.CompletedProcess[str]:
        assert cwd == tmp_path and not kwargs.get("shell")
        if cmd[1] == "grompp":
            assert "-maxwarn" not in cmd
            (cwd / "run.tpr").write_bytes(b"synthetic")
        elif cmd[1] == "mdrun":
            assert cmd[cmd.index("-nt") + 1] == "1"
            (cwd / "run.log").write_text("GROMACS version: mock\nPrecision: mixed\n")
            for name in ("run.edr", "run.trr"):
                (cwd / name).write_bytes(b"synthetic")
        elif cmd[1] == "energy":
            assert "-dp" in cmd
            assert (
                input == "Potential\nKinetic-En.\nTotal-Energy\nTemperature\nPressure\n0\n"
            )
            (cwd / "energy.xvg").write_text(XVG)
        return subprocess.CompletedProcess(cmd, 0)

    with (
        patch("kidepolku.gromacs.shutil.which", return_value="gmx"),
        patch("kidepolku.gromacs.subprocess.run", side_effect=engine) as process,
        pytest.warns(RuntimeWarning, match="Too few"),
    ):
        run = pair().run(steps=1, backend=GROMACS(directory=tmp_path))
    assert [c.args[0][1] for c in process.call_args_list] == ["grompp", "mdrun", "energy"]
    assert run.temperature.value == 85 * K and run.temperature.uncertainty is None
    assert run.pressure.value == -250000 * Pa
    assert run.potential_energy.value == -1 * kJ_per_mol
    record = json.loads((tmp_path / "provenance.json").read_text())
    assert record["version"] == "mock" and record["degrees_of_freedom"] == 3
    for name in (
        "run.mdp",
        "system.top",
        "system.gro",
        "run.trr",
        "energy.xvg",
        "thermo.csv",
    ):
        assert (
            record["sha256"][name]
            == hashlib.sha256((tmp_path / name).read_bytes()).hexdigest()
        )


@pytest.mark.parametrize(
    ("before", "after"),
    [
        ("kJ/mol", "kcal/mol"),
        ("Time (ps)", "Time (fs)"),
        ("Kinetic En.", "Temperature"),
        ("0.002000", "0.003000"),
        ("0.060093983815", "1.060093983815"),
        ("85 -2.5", "42.5 -2.5"),
        ("85 -2.5", "85 nan"),
        ("85 -2.5", "85"),
        (XVG.splitlines()[-1], ""),
    ],
)
def test_inconsistent_xvg_is_rejected(tmp_path: Path, before: str, after: str) -> None:
    path = tmp_path / "energy.xvg"
    path.write_text(XVG.replace(before, after))
    with pytest.raises(ValueError):
        _read_xvg(path, 1, 0.002, 2)
