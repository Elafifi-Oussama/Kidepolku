"""Check M1 preparation, early rejection and actual two-site LAMMPS results."""

import hashlib
import json
import shutil
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import (
    GROMACS,
    LAMMPS,
    NPT,
    NVE,
    NVT,
    Atom,
    Box,
    K,
    NeonHellmann2021,
    OpenMM,
    Simulation,
    System,
    Thermostat,
    angstrom,
    e,
    fs,
    g_per_mol,
    kJ_per_mol,
    nm,
)
from kidepolku.neon import FILENAME, SHA256


@pytest.fixture(scope="module")
def model() -> NeonHellmann2021:
    return NeonHellmann2021.feynman_hibbs(temperature=30.26 * K)


def pair(
    model: NeonHellmann2021,
    r: float = 3.2,
    *,
    symbol: str = "Ne",
    mass: float = 20.1797,
    charge: float = 0,
) -> Simulation:
    atoms = [
        Atom(symbol, (x * angstrom, 1 * nm, 1 * nm), charge * e, mass * g_per_mol)
        for x in (0, r)
    ]
    return Simulation(
        System.from_atoms(atoms, Box.cubic(4 * nm)),
        NVT(model.temperature, Thermostat(100 * fs)),
        0.5 * fs,
        42,
        model,
    )


def test_original_table_and_settings(model: NeonHellmann2021, tmp_path: Path) -> None:
    plan = LAMMPS(directory=tmp_path).prepare(pair(model), 10)
    assert "energy jump" in str(plan.report)
    data = (tmp_path / FILENAME).read_bytes()
    assert data == model.table.encode("ascii")
    assert hashlib.sha256(data).hexdigest() == SHA256 == plan.hashes[FILENAME]
    script = (tmp_path / "in.lammps").read_text()
    assert "units real" in script and "pair_style table linear 60000" in script
    assert f"pair_coeff 1 1 {FILENAME} HELLMANN2021_FH2" in script
    assert "lj/cut" not in script and "shift" not in script
    assert "halt 1 v_min_pair < 1.21 error hard" in script
    assert "CC BY 4.0" in script
    meta = json.loads((tmp_path / "provenance.json").read_text())
    spec = meta["inputs"]["potential"]
    assert spec["temperature_K"] == 30.26 and spec["table_sha256"] == SHA256
    assert spec["doi"] == "10.5281/zenodo.22110423" and spec["source"] == model.source
    assert spec["mass_g_per_mol"] == 20.1797 and spec["model"] == "M1"
    assert meta["backend"]["pair_table"]["grid"] == "R"
    assert meta["backend"]["pair_table"]["internal_grid"] == "RSQ"


def test_invalid_setups(model: NeonHellmann2021, tmp_path: Path) -> None:
    good = pair(model)
    for sim in (
        replace(good, ensemble=NVT(31 * K)),
        replace(good, ensemble=NVE(initial_temperature=30.26 * K)),
        replace(good, ensemble=NPT()),
        pair(model, 1.2),
        pair(model, 39),
        pair(model, symbol="Ar"),
        pair(model, mass=20),
        pair(model, charge=1),
        replace(good, system=replace(good.system, box=Box.cubic(3 * nm))),
    ):
        assert not sim.check(LAMMPS()).ok
        with pytest.raises(ValueError, match="M1|NPT"):
            LAMMPS(directory=tmp_path).prepare(sim, 5)
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("engine", [GROMACS(), OpenMM()])
def test_unsupported_before_launch(
    model: NeonHellmann2021, engine: GROMACS | OpenMM, tmp_path: Path
) -> None:
    sim = pair(model)
    assert not sim.check(engine).ok
    with (
        patch("kidepolku.gromacs.subprocess.run") as process,
        patch("kidepolku._openmm_lj.import_module") as loader,
    ):
        with pytest.raises(ValueError, match="M1"):
            sim.run(10, replace(engine, directory=tmp_path))
        process.assert_not_called()
        loader.assert_not_called()
    assert not list(tmp_path.iterdir())


@pytest.mark.skipif(shutil.which("lmp") is None, reason="Optional local LAMMPS")
@pytest.mark.parametrize(
    "r", [1.21, 2.5, 2.8, 3.0, 3.1276, 3.2, 3.5, 4, 13.5, 14, 14.999, 15, 15.1]
)
def test_real_pair(model: NeonHellmann2021, tmp_path: Path, r: float) -> None:
    backend = LAMMPS(directory=tmp_path, forces=True, dump_every=1, thermo_every=1)
    with pytest.warns(RuntimeWarning, match="Too few"):
        run = pair(model, r).run(10 if r == 3.2 else 1, backend)
    assert run.hashes[FILENAME] == SHA256
    assert run.thermo[0].temperature.value == pytest.approx(30.26)
    u = run.thermo[0].potential_energy.to(kJ_per_mol).value
    forces = run.trajectory[0].forces
    assert forces
    f = forces[1][0].to(kJ_per_mol / nm).value
    assert forces[0][0].value == pytest.approx(-f, abs=1e-12)
    if r >= 15:
        assert u == f == 0
        return
    # LAMMPS uses independent linear interpolants of U and F/r in r².
    du = abs(u - model.pair_energy(r * angstrom).value)
    df = abs(f - model.pair_force(r * angstrom).value)
    print(r, u, f, du, df)
    if r == 1.21:
        assert du < 0.003 and df < 0.15
    elif r >= 13.5:
        assert du < 1e-12 and df < 2e-10
    else:
        assert du < 3e-6 and df < 1.6e-4


@pytest.mark.skipif(shutil.which("lmp") is None, reason="Optional local LAMMPS")
def test_halt_when_pair_crosses_guard(model: NeonHellmann2021, tmp_path: Path) -> None:
    # This two-site Gaussian draw approaches the guard during the first step.
    sim = replace(pair(model, 1.21000001), seed=43, timestep=0.001 * fs)
    assert sim.check().ok
    with pytest.raises(RuntimeError, match="LAMMPS exited"):
        sim.run(1, LAMMPS(directory=tmp_path))
    assert "fix-id guard" in (tmp_path / "screen.txt").read_text().lower()
