"""Neon overlay contract and opt-in checks with the original external plugin."""

import hashlib
import itertools
import json
import math
import os
import shutil
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import (
    GROMACS,
    LAMMPS,
    NVT,
    Atom,
    Box,
    K,
    LAMMPSRun,
    NeonHellmann2021,
    OpenMM,
    Simulation,
    System,
    Thermostat,
    angstrom,
    e,
    fs,
    kJ_per_mol,
    neon,
    nm,
)
from kidepolku.lammps.ne3 import verified_root
from kidepolku.lammps.parse import parse_thermo

# Elafifi, Zenodo 10.5281/zenodo.22110423, plugin/tests/in.neon3b_triplet,
# validate_triplet.py and forces.dump. Coordinates in Å, forces in kcal/(mol Å).
TRIANGLE = ((0.0, 0.0), (3.0, 0.0), (0.875, 3.3888604279314896))
REFERENCE = (
    (-0.00071350574153649922, -0.00041895487349923228, 0.0),
    (0.00087998183825387859, -0.00043799989208181202, 0.0),
    (-0.00016647609671737937, 0.00085695476558104436, 0.0),
)
KB_REAL = 0.0019872067
PLUGIN_DIR = os.getenv("KIDEPOLKU_NEON_PLUGIN")
real = pytest.mark.skipif(
    not PLUGIN_DIR or not shutil.which("lmp"),
    reason="Requires KIDEPOLKU_NEON_PLUGIN and lmp",
)
Points = tuple[tuple[float, float], ...]


@pytest.fixture(scope="module")
def m3() -> NeonHellmann2021:
    return NeonHellmann2021.feynman_hibbs(temperature=30.26 * K, three_body=True)


def simulation(
    model: NeonHellmann2021, points: Points = TRIANGLE, side: float = 5.0
) -> Simulation:
    atoms = [
        Atom("Ne", (x * angstrom, y * angstrom, 0 * angstrom), 0 * e, model.mass)
        for x, y in points
    ]
    return Simulation(
        System.from_atoms(atoms, Box.cubic(side * nm)),
        NVT(model.temperature, Thermostat(100 * fs)),
        0.5 * fs,
        42,
        model,
    )


def test_overlay(m3: NeonHellmann2021) -> None:
    m1 = replace(m3, three_body=False)
    assert m3.model == "M3" and m1.model == "M1"
    assert m3.parameters["atm_nu"] == 12248 * K * angstrom**9
    assert m3.parameters["damping_b"] == 2.3718558448493 / angstrom
    assert m3.parameters["ne3_fh"] is False
    assert m3.parameters["atm_edge_switch"] == (19 * angstrom, 20 * angstrom)
    assert m3.parameters["atm_geometric_switch"] == (9 * angstrom, 10 * angstrom)
    assert m3.parameters["short_perimeter_switch"] == (19 * angstrom, 20 * angstrom)
    assert m1.source in m3.source and neon.PLUGIN_SHA256 in m3.source
    assert m1.pair_energy(3 * angstrom) == m3.pair_energy(3 * angstrom)
    assert m1.pair_force(3 * angstrom) == m3.pair_force(3 * angstrom)
    with pytest.raises(ValueError, match="three_body"):
        replace(m3, three_body=json.loads("1"))
    with pytest.raises(ValueError, match="30.26"):
        replace(m3, temperature=31 * K)


def test_constraints(m3: NeonHellmann2021) -> None:
    assert simulation(m3).check().ok
    for invalid in (
        simulation(m3, TRIANGLE[:2]),
        simulation(m3, side=4),
        simulation(m3, ((0.0, 0.0), (1.2, 0.0), (3.0, 4.0))),
    ):
        assert not invalid.check().ok
    for engine in (GROMACS(), OpenMM()):
        with (
            patch("kidepolku.gromacs.subprocess.run") as process,
            patch("kidepolku._openmm_lj.import_module") as loader,
        ):
            with pytest.raises(ValueError, match="M3"):
                simulation(m3).run(1, engine)
            process.assert_not_called()
            loader.assert_not_called()


def test_preparation(m3: NeonHellmann2021, tmp_path: Path) -> None:
    sim = simulation(m3)
    assert not sim.check(LAMMPS()).ok
    plan = LAMMPS(directory=tmp_path).prepare(sim, 10)
    script = (tmp_path / "in.lammps").read_text()
    assert "plugin load ${ne3_root}/binary/neon3bplugin.so" in script
    assert script.count("is_available(pair,neon3b/") == 2
    assert (
        "hybrid/overlay table linear 60000 neon3b/damped-atm 19 20 9 10 neon3b/short 19 20"
        in script
    )
    assert "pair_coeff 1 1 neon3b/damped-atm ${ne3_root}/parameters/Ne.atm.params" in script
    assert "halt 1 v_min_pair < 1.21 error hard" in script
    assert plan.hashes[neon.FILENAME] == neon.SHA256
    assert not list(tmp_path.glob("*.so"))
    meta = json.loads((tmp_path / "provenance.json").read_text())
    spec = meta["inputs"]["potential"]
    assert spec["model"] == "M3" and spec["ne3"]["fh_correction"] is False
    assert spec["ne3"]["perimeter_A"] == [19, 20]
    plugin = meta["backend"]["external_plugin"]
    assert plugin["required_sha256"] == {
        neon.PLUGIN: neon.PLUGIN_SHA256,
        neon.PARAMS: neon.PARAMS_SHA256,
    }
    assert not plugin["verified_before_launch"]


def test_reject_unverified(
    tmp_path: Path, m3: NeonHellmann2021, monkeypatch: pytest.MonkeyPatch
) -> None:
    with patch("shutil.which", return_value="lmp"), patch("subprocess.run") as process:
        with pytest.raises(FileNotFoundError, match="neon_plugin"):
            simulation(m3).run(1, LAMMPS(directory=tmp_path / "output"))
        process.assert_not_called()
    with pytest.raises(ValueError, match="path"):
        verified_root(tmp_path / "$unsafe")
    for filename in (neon.PLUGIN, neon.PARAMS):
        with pytest.raises(FileNotFoundError, match=filename):
            verified_root(tmp_path)
        path = tmp_path / filename
        path.parent.mkdir()
        path.write_bytes(b"invalid")
        with pytest.raises(ValueError, match="SHA-256"):
            verified_root(tmp_path)
        monkeypatch.setattr(neon, "PLUGIN_SHA256", hashlib.sha256(b"invalid").hexdigest())


def test_incompatible(
    tmp_path: Path, m3: NeonHellmann2021, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("LAMMPS_PLUGIN_PATH", "unrelated")
    with (
        patch("shutil.which", return_value="lmp"),
        patch("kidepolku.lammps.runner.verified_root", return_value=tmp_path),
        patch("subprocess.run") as process,
    ):
        process.return_value.returncode = 1
        with pytest.raises(RuntimeError, match="Ne3 plugin compatibility"):
            simulation(m3).run(1, LAMMPS(directory=tmp_path))
        assert process.call_args.args[0][-3:] == ["-var", "ne3_root", str(tmp_path)]
        assert "LAMMPS_PLUGIN_PATH" not in process.call_args.kwargs["env"]


def test_thermo_closure(tmp_path: Path) -> None:
    path = tmp_path / "log"
    header = "units real\nthermo_modify norm no\nStep Temp Press PotEng KinEng TotEng c_m1 c_atm c_short\n"
    path.write_text(header + "0 30 1 2 1 3 1 0 0\nLoop time of 1\n")
    with pytest.raises(ValueError, match="components disagree"):
        parse_thermo(path, three_body=True)
    with pytest.raises(ValueError, match="Expected one table"):
        parse_thermo(path)


def run(model: NeonHellmann2021, points: Points = TRIANGLE, steps: int = 1) -> LAMMPSRun:
    backend = LAMMPS(neon_plugin=PLUGIN_DIR, forces=True, thermo_every=1, dump_every=1)
    with pytest.warns(RuntimeWarning, match="Too few"):
        return simulation(model, points).run(steps, backend)


def sectors(result: LAMMPSRun) -> tuple[float, float]:
    row = result.thermo[0]
    assert row.damped_atm_energy is not None and row.short_range_energy is not None
    return row.damped_atm_energy.value / 4.184, row.short_range_energy.value / 4.184


@real
def test_reference_and_symmetry(
    m3: NeonHellmann2021, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.chdir(tmp_path)
    m1 = run(replace(m3, three_body=False), steps=10)
    base = m1.trajectory[0].forces
    assert base
    for order in itertools.permutations(range(3)):
        result = run(m3, tuple(TRIANGLE[i] for i in order), 10 if order == (0, 1, 2) else 1)
        meta = json.loads((result.directory / "provenance.json").read_text())
        assert meta["backend"]["external_plugin"]["verified_before_launch"]
        assert result.thermo[0].pair_energy is not None
        assert result.thermo[0].pair_energy.value == pytest.approx(
            m1.thermo[0].potential_energy.value, abs=1e-12
        )
        energy = sum(sectors(result))
        assert energy == pytest.approx(0.27277297467340933 * KB_REAL, abs=1e-13)
        forces = result.trajectory[0].forces
        assert forces
        errors = []
        for i, j in enumerate(order):
            for k in range(3):
                value = (forces[i][k] - base[j][k]).to(kJ_per_mol / nm).value / 41.84
                errors.append(abs(value - REFERENCE[j][k]))
        print(order, energy, max(errors))
        assert max(errors) < 1e-12


@real
def test_trimer_derivative(
    m3: NeonHellmann2021, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.chdir(tmp_path)
    h = 1e-4
    errors = []
    for i, k in itertools.product(range(3), range(2)):
        energies = []
        for delta in (-h, h):
            points = [(x + 2, y + 2) for x, y in TRIANGLE]
            x, y = points[i]
            points[i] = (x + delta, y) if k == 0 else (x, y + delta)
            energies.append(sum(sectors(run(m3, tuple(points)))))
        errors.append(abs((energies[0] - energies[1]) / (2 * h) - REFERENCE[i][k]))
    print("Maximum centered difference error", max(errors))
    assert max(errors) < 1e-9


def switch(x: float, start: float) -> float:
    t = min(1.0, max(0.0, x - start))
    return 1 - 10 * t**3 + 15 * t**4 - 6 * t**5


@real
@pytest.mark.parametrize(
    ("side", "base"),
    [
        (6.0, 6.0),
        (6.5, 6.5),
        (7.0, 6.0),
        (7.0, 7.0),
        (9.5, 9.5),
        (10.0, 10.0),
        (19.5, 2.0),
        (20.0, 2.0),
        (20.1, 2.0),
    ],
)
def test_switches(
    m3: NeonHellmann2021,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    side: float,
    base: float,
) -> None:
    monkeypatch.chdir(tmp_path)
    points = ((0.0, 0.0), (base, 0.0), (base / 2, math.sqrt(side**2 - base**2 / 4)))
    result = run(m3, points)
    atm, short = sectors(result)
    # Independent isosceles ATM formula from the audit. Two equal base angles.
    cosine = base / (2 * side)
    product = side**2 * base
    expected = 12248 * (1 + 3 * cosine**2 * (1 - 2 * cosine**2)) / product**3
    expected *= switch(product ** (1 / 3), 9)
    for r in (side, side, base):
        x = 2.3718558448493 * r
        expected *= switch(r, 19) * (1 - math.exp(-x) * (1 + x + x * x / 2 + x**3 / 6))
    print(side, base, atm, short, expected * KB_REAL)
    assert atm == pytest.approx(expected * KB_REAL, rel=1e-9, abs=1e-20)
    if 2 * side + base >= 20:
        assert short == 0
    else:
        assert short != 0
    if side >= 20 or side == base == 10:
        assert atm == 0
        assert (
            result.trajectory[0].forces
            == run(replace(m3, three_body=False), points).trajectory[0].forces
        )


@real
def test_overlay_preserves_halt(m3: NeonHellmann2021, tmp_path: Path) -> None:
    sim = replace(
        simulation(m3, ((0.0, 0.0), (1.21000001, 0.0), (3.0, 4.0))),
        seed=43,
        timestep=0.001 * fs,
    )
    backend = LAMMPS(directory=tmp_path, neon_plugin=PLUGIN_DIR)
    assert sim.check(backend).ok
    with pytest.raises(RuntimeError, match="pair-distance guard"):
        sim.run(1, backend)
    assert "fix-id guard" in (tmp_path / "screen.txt").read_text().lower()
