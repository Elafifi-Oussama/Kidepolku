"""Small NVT checks for compression-positive neon pressures and sector virials."""

import hashlib
import itertools
import json
import math
import os
import shutil
import subprocess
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
    MPa,
    NeonHellmann2021,
    OpenMM,
    Pa,
    Simulation,
    System,
    Thermostat,
    angstrom,
    e,
    fs,
    kJ_per_mol,
    nm,
)
from kidepolku.lammps import stress
from kidepolku.lammps.ne3 import verified_root
from kidepolku.lammps.parse import Thermo

PLUGIN = os.getenv("KIDEPOLKU_NEON_PLUGIN")
LOCAL = pytest.mark.skipif(not shutil.which("lmp"), reason="Optional lmp")
EXTERNAL = pytest.mark.skipif(
    not PLUGIN or not shutil.which("lmp"), reason="Requires lmp and KIDEPOLKU_NEON_PLUGIN"
)
# Rotate the Stage 4c triangle to exercise all shear entries away from the boundary.
H = 3.3888604279314896
TRIANGLE = ((20.0, 20.0, 20.0), (23.0, 20.0, 20.0), (20.875, 20 + 0.8 * H, 20 + 0.6 * H))
FREE = ((5.0, 5.0, 5.0), (25.0, 5.0, 5.0), (5.0, 25.0, 5.0))


def study(m3: bool = False, free: bool = False, scale: float = 1.0) -> Simulation:
    potential = NeonHellmann2021.feynman_hibbs(temperature=30.26 * K, three_body=m3)
    atoms = [
        Atom(
            "Ne",
            (x * scale * angstrom, y * scale * angstrom, z * scale * angstrom),
            0 * e,
            potential.mass,
        )
        for x, y, z in (FREE if free else TRIANGLE)
    ]
    return Simulation(
        System.from_atoms(atoms, Box.cubic(5 * scale * nm)),
        NVT(potential.temperature, Thermostat(100 * fs)),
        0.5 * fs,
        42,
        potential,
    )


@pytest.mark.parametrize("m3", [False, True])
def test_request(tmp_path: Path, m3: bool) -> None:
    original = study(m3)
    sim = original.sample_stress(every=5)
    assert original.stress_every is None
    for invalid in [0, -1, True, json.loads("1.5"), json.loads("null")]:
        with pytest.raises(ValueError, match="positive integer"):
            original.sample_stress(every=invalid)
    with pytest.raises(ValueError, match="neon"):
        replace(sim, potential=None)
    plan = LAMMPS(directory=tmp_path).prepare(sim, steps=12)
    text = (plan.directory / "in.lammps").read_text()
    assert "halt 1 v_min_pair < 1.21 error hard" in text
    assert "fix sample all ave/time 5 1 5" in text
    assert "pressure thermo_temp ke" in text
    if m3:
        for style in ("table", "neon3b/damped-atm", "neon3b/short"):
            assert f"pressure NULL pair/hybrid {style}" in text
    else:
        assert "pressure NULL pair\n" in text and "pair/hybrid" not in text
    meta = json.loads((tmp_path / "provenance.json").read_text())["backend"]["stress"]
    assert meta["samples"] == 3 and meta["every_steps"] == 5 and meta["interval_fs"] == 2.5
    assert meta["components"] == ["xx", "yy", "zz", "xy", "xz", "yz"]
    assert meta["MPa_per_atm"] == 0.101325 and meta["unit"] == "MPa"
    assert len(meta["channels"]) == (5 if m3 else 3)
    with (
        patch("kidepolku.gromacs.subprocess.run") as process,
        patch("kidepolku._openmm_lj.import_module") as loader,
    ):
        for engine in (GROMACS(), OpenMM()):
            assert not sim.check(engine).ok
            with pytest.raises(ValueError, match="stress sampling"):
                sim.run(10, engine)
        process.assert_not_called()
        loader.assert_not_called()


def test_reader(tmp_path: Path) -> None:
    cols = " ".join(
        f"c_{name}[{i}]"
        for name in ("thermo_press", "kinetic", "pair2")
        for i in range(1, 7)
    )
    title = "# Kidepolku units real: step K kcal/mol atm (xx yy zz xy xz yz)"
    header = f"{title}\n# TimeStep c_thermo_temp c_thermo_pe c_thermo_press {cols}\n"
    data = "0 30 -1 2 1 2 3 -4 5 6 1 1 1 0 0 0 0 1 2 -4 5 6\n"
    path = tmp_path / "stress.dat"
    path.write_text(header + data)
    row = stress.read(
        path, three_body=False, every=5, steps=4, timestep=0.5 * fs, thermo=()
    )[0]
    assert row.pressure == 0.20265 * MPa and row.pressure.to(Pa) == 202650 * Pa
    assert row.total.xy == -0.4053 * MPa and row.total.matrix[2][1] == row.total.yz
    assert row.temperature == 30 * K and row.potential_energy == -4.184 * kJ_per_mol
    assert row.three_body is None
    wrong = Thermo(
        0, 30 * K, 1 * Pa, -4.184 * kJ_per_mol, 0 * kJ_per_mol, -4.184 * kJ_per_mol
    )
    with pytest.raises(ValueError, match="thermo"):
        stress.read(
            path, three_body=False, every=5, steps=4, timestep=0.5 * fs, thermo=(wrong,)
        )
    for bad in (
        header,
        header + data + data,
        header + data[2:],
        header + "1" + data[1:],
        header + data.replace("30", "nan"),
        header + data.replace("2 1 2", "3 1 2"),
        header + data.replace("-4", "4", 1),
        header.replace("atm", "Pa") + data,
        header.replace("kinetic", "pair2") + data,
    ):
        path.write_text(bad)
        with pytest.raises(ValueError):
            stress.read(
                path, three_body=False, every=5, steps=4, timestep=0.5 * fs, thermo=()
            )


def execute(sim: Simulation, directory: Path) -> LAMMPSRun:
    backend = LAMMPS(
        directory=directory,
        neon_plugin=PLUGIN,
        thermo_every=7,
        dump_every=5,
        velocities=True,
        forces=True,
    )
    with pytest.warns(RuntimeWarning, match="Too few"):
        run = sim.sample_stress(every=5).run(20, backend)
    assert [s.step for s in run.stress] == [0, 5, 10, 15, 20]
    assert [s.time for s in run.stress] == [i * 2.5 * fs for i in range(5)]
    assert [r.step for r in run.thermo] == [0, 7, 14, 20]
    raw = (directory / "stress.dat").read_bytes()
    meta = json.loads((directory / "provenance.json").read_text())
    assert meta["files_sha256"]["stress.dat"] == hashlib.sha256(raw).hexdigest()
    return run


def check_virial(run: LAMMPSRun) -> None:
    # units real constants from LAMMPS update.cpp. All atoms remain in one image.
    scale = 68568.415 * 0.101325 / 50**3
    mass = 20.1797 * 48.88821291**2
    errors = []
    asymmetry = []
    traces = []
    closure = []
    for row, frame in zip(run.stress, run.trajectory, strict=True):
        assert frame.step == row.step and frame.forces and frame.velocities
        traces.append(abs((row.total.pressure - row.pressure).value))
        for i, j in itertools.product(range(3), repeat=2):
            kin = (
                mass
                * scale
                * math.fsum(
                    v[i].to(angstrom / fs).value * v[j].to(angstrom / fs).value
                    for v in frame.velocities
                )
            )
            # Convert kJ/(mol nm) to kcal/(mol Å) and form all nine r_i F_j entries.
            virial = scale * math.fsum(
                r[i].to(angstrom).value * f[j].to(kJ_per_mol / nm).value / 41.84
                for r, f in zip(frame.positions, frame.forces, strict=True)
            )
            total = row.total.matrix[i][j].value
            assert total == row.total.matrix[j][i].value
            errors.extend(
                [abs(kin - row.kinetic.matrix[i][j].value), abs(kin + virial - total)]
            )
            reverse = scale * math.fsum(
                r[j].to(angstrom).value * f[i].to(kJ_per_mol / nm).value / 41.84
                for r, f in zip(frame.positions, frame.forces, strict=True)
            )
            asymmetry.append(abs(virial - reverse))
            three = row.three_body
            closure.append(
                abs(
                    total
                    - row.kinetic.matrix[i][j].value
                    - row.pair.matrix[i][j].value
                    - (three.matrix[i][j].value if three else 0)
                )
            )
    print(
        "MPa maxima: virial, symmetry, trace/3, closure",
        max(errors),
        max(asymmetry),
        max(traces),
        max(closure),
    )
    assert max(errors + asymmetry + traces + closure) < 1e-12


@LOCAL
def test_free_neon(tmp_path: Path) -> None:
    run = execute(study(free=True), tmp_path)
    for row in run.stress:
        assert row.kinetic == row.total and all(v.value == 0 for v in row.pair)
        assert row.three_body is None
        # Three atoms with center-of-mass velocity removed have six thermal DOF.
        expected = 2 * 0.0019872067 * row.temperature.value * 68568.415 * 0.101325 / 50**3
        assert row.pressure.value == pytest.approx(expected, abs=1e-14)
    print("Noninteracting MPa", run.stress[0].pressure.value)
    check_virial(run)


@LOCAL
def test_pair_virial(tmp_path: Path) -> None:
    check_virial(execute(study(), tmp_path))


@EXTERNAL
def test_same_frame_difference(tmp_path: Path) -> None:
    m1 = execute(study(), tmp_path / "m1")
    m3 = execute(study(True), tmp_path / "m3")
    check_virial(m3)
    assert m1.trajectory[0].positions == m3.trajectory[0].positions
    assert m1.trajectory[0].velocities == m3.trajectory[0].velocities
    a, b = m1.stress[0], m3.stress[0]
    assert b.three_body and b.damped_atm and b.short_range
    direct = b.three_body.pressure
    delta = b.pressure - a.pressure
    print(
        "M1 M3 delta ATM short residual MPa",
        a.pressure.value,
        b.pressure.value,
        delta.value,
        b.damped_atm.pressure.value,
        b.short_range.pressure.value,
        (delta - direct).value,
    )
    assert abs(direct.value) > 1e-5 and abs((delta - direct).value) < 1e-12
    for i in range(6):
        assert abs((b.total[i] - a.total[i] - b.three_body[i]).value) < 1e-12


@LOCAL
@pytest.mark.parametrize("m3", [False, pytest.param(True, marks=EXTERNAL)])
def test_atomic_stress_sign(tmp_path: Path, m3: bool) -> None:
    # Test-only reduction in a separate run. The public API returns global pressure.
    plan = LAMMPS(directory=tmp_path).prepare(study(m3).sample_stress(every=5), 10)
    additions = """compute atomic all stress/atom NULL
compute summed all reduce sum c_atomic[*]
fix compare all ave/time 5 1 5 c_summed[*] file atomic.dat format " %.17g"
"""
    script = (
        (plan.directory / "in.lammps").read_text().replace("run 10", additions + "run 10")
    )
    (tmp_path / "verify.in").write_text(script)
    args = ["lmp", "-in", "verify.in"]
    if m3:
        args += ["-var", "ne3_root", str(verified_root(PLUGIN))]
    env = os.environ.copy()
    env.pop("LAMMPS_PLUGIN_PATH", None)
    subprocess.run(args, cwd=tmp_path, check=True, env=env, capture_output=True)
    atomic = (tmp_path / "atomic.dat").read_text().splitlines()[2:]
    total = (tmp_path / "stress.dat").read_text().splitlines()[2:]
    assert len(atomic) == len(total) == 3
    differences = []
    for a, b in zip(atomic, total, strict=True):
        assert a.split()[0] == b.split()[0]
        for x, y in zip(a.split()[1:], b.split()[4:10], strict=True):
            differences.append(abs(-float(x) / 50**3 - float(y)) * 0.101325)
    print("Atomic reduction MPa", m3, max(differences))
    assert max(differences) < 1e-12


@EXTERNAL
def test_ne3_sector_dilation(tmp_path: Path) -> None:
    # Scale both positions and box. Compare each initial virial with -dE/dV.
    h = 1e-5
    energies = []
    rows = []
    for label, scale in (("contract", 1 - h), ("central", 1.0), ("expand", 1 + h)):
        backend = LAMMPS(neon_plugin=PLUGIN, directory=tmp_path / label)
        with pytest.warns(RuntimeWarning, match="Too few"):
            run = study(True, scale=scale).sample_stress(every=5).run(1, backend)
        assert len(run.stress) == 1
        rows.append(run.stress[0])
        thermo = run.thermo[0]
        assert thermo.damped_atm_energy and thermo.short_range_energy
        energies.append((thermo.damped_atm_energy.value, thermo.short_range_energy.value))
    dv = 50**3 * ((1 + h) ** 3 - (1 - h) ** 3)
    for i, sector in enumerate((rows[1].damped_atm, rows[1].short_range)):
        assert sector
        numeric = (energies[0][i] - energies[2][i]) / 4.184 / dv * 68568.415 * 0.101325
        print("Dilation MPa", i, numeric, abs(numeric - sector.pressure.value))
        assert abs(numeric - sector.pressure.value) < 1e-10
