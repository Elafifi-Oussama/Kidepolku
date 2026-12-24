"""Argon bath selection, actual half-step observables and shared trajectory clock."""

import hashlib
import json
import math
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

import kidepolku as kp
from kidepolku._openmm_lj import _internal_energy
from kidepolku._portable import initial_state


def argon(symbol: str = "Ar", mass: float = 39.948) -> kp.Simulation:
    atom = kp.Atom(symbol, mass=mass * kp.g_per_mol, charge=0 * kp.e)
    return kp.Simulation(
        kp.System.from_atoms([atom] * 216, kp.Box.cubic(2.2 * kp.nm)).on_grid((6, 6, 6)),
        kp.NVT(85 * kp.K, kp.Thermostat(100 * kp.fs)),
        2 * kp.fs,
        42,
        kp.LennardJones.for_substance("argon"),
    )


def test_thermostat_is_opt_in(tmp_path: Path) -> None:
    sim = argon()
    assert sim.check(kp.OpenMM.langevin_middle()).ok
    assert not sim.check(kp.OpenMM()).ok
    with pytest.raises(ValueError, match="microcanonical"):
        initial_state(sim, 100)
    with patch("kidepolku._openmm_lj.import_module", side_effect=ImportError) as load:
        with pytest.raises(RuntimeError, match="openmm"):
            sim.run(10, kp.OpenMM.langevin_middle(directory=tmp_path))
        load.assert_called_once_with("openmm")
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("every", [True, 0, -1, 1.5, None])
def test_bad_stride(every: int) -> None:
    with pytest.raises(ValueError, match="stride"):
        kp.OpenMM.langevin_middle(every=every)


def test_refuse_before_engine_or_directory(tmp_path: Path) -> None:
    sim = argon()
    adapter = kp.OpenMM.langevin_middle(directory=tmp_path / "bath", every=25)
    with patch("kidepolku._openmm_lj.import_module") as loader:
        for bad in (
            argon("Ne"),
            argon(mass=40),
            replace(
                sim, ensemble=kp.NVE(initial_temperature=85 * kp.K, shared_velocities=True)
            ),
            replace(sim, ensemble=kp.NVT(85 * kp.K)),
            replace(sim, ensemble=kp.NVT(85 * kp.K, kp.Thermostat(0 * kp.fs))),
            replace(sim, ensemble=kp.NVT(85 * kp.K, kp.Thermostat(1 * kp.nm))),
            replace(sim, ensemble=kp.NVT(-1 * kp.K, kp.Thermostat(1 * kp.fs))),
            replace(sim, ensemble=kp.NPT(85 * kp.K, 1 * kp.bar)),
            replace(sim, potential=kp.LennardJones.for_substance("argon", shift=False)),
            replace(
                sim, potential=kp.LennardJones.for_substance("argon", cutoff=1.1 * kp.nm)
            ),
            replace(sim, seed=None),
            replace(sim, seed=True),
            replace(sim, seed=900_000_001),
        ):
            assert not bad.check(adapter).ok
            with pytest.raises(ValueError):
                bad.run(100, adapter)
        for steps in (0, -1, 1, 24, 51):
            with pytest.raises(ValueError):
                sim.run(steps, adapter)
        loader.assert_not_called()
    assert not list(tmp_path.iterdir())


def test_translation_projection_is_only_a_measurement() -> None:
    np = pytest.importorskip("numpy")
    v = np.array([[4.0, 7.0, 6.0], [6.0, 3.0, 6.0]])
    saved = v.copy()
    assert _internal_energy(v, 39.948) == pytest.approx(5 * 39.948)
    assert np.array_equal(v, saved)
    with pytest.raises(ValueError, match="Nonfinite"):
        _internal_energy(v * np.nan, 39.948)


def test_real_kinetics_and_provenance(tmp_path: Path) -> None:
    mm = pytest.importorskip("openmm")
    np = pytest.importorskip("numpy")
    sim = argon()
    backend = kp.OpenMM.langevin_middle(every=5, directory=tmp_path)
    run = sim.run(duration=2 * kp.ps, backend=backend)
    meta = json.loads((tmp_path / "provenance.json").read_bytes())
    assert meta["inputs"]["ensemble"] == dict(
        name="NVT", temperature_K=85, thermostat={"coupling_fs": 100}
    )
    assert meta["platform"] == "CPU"
    assert meta["platform_properties"] == {"Threads": "1", "DeterministicForces": "true"}
    assert meta["degrees_of_freedom"] == 645
    assert meta["seed"] == 42 and meta["noise_seed"] == 10042
    assert meta["sample_every"] == 5 and meta["steps"] == 1000
    assert meta["integrator"] == "LangevinMiddleIntegrator"
    assert "Staggered" in meta["limits"]
    integrator = mm.XmlSerializer.deserialize((tmp_path / "integrator.xml").read_text())
    u = mm.unit
    assert isinstance(integrator, mm.LangevinMiddleIntegrator)
    assert integrator.getTemperature().value_in_unit(u.kelvin) == 85
    assert integrator.getStepSize().value_in_unit(u.femtosecond) == 2
    assert integrator.getRandomNumberSeed() == 10042
    assert (
        integrator.getFriction().value_in_unit(u.picosecond**-1)
        == meta["friction_per_ps"]
        == 10
    )
    for name in (
        "velocities_nm_ps.npy",
        "system.xml",
        "integrator.xml",
        "initial.xml",
        "final.xml",
        "thermo.csv",
        "trajectory.dcd",
        "trajectory.dcd.atoms.json",
    ):
        assert (
            hashlib.sha256((tmp_path / name).read_bytes()).hexdigest()
            == meta["sha256"][name]
        )
    velocities = np.load(tmp_path / "velocities_nm_ps.npy", allow_pickle=False)
    assert velocities.shape == (201, 216, 3)
    assert np.array_equal(velocities[0], meta["initial_velocities_nm_ps"])
    final = mm.XmlSerializer.deserialize((tmp_path / "final.xml").read_text())
    assert np.allclose(
        velocities[-1],
        final.getVelocities(asNumpy=True).value_in_unit(u.nanometer / u.picosecond),
        atol=1e-14,
        rtol=0,
    )
    # Independent subtraction of translational energy from total kinetic energy.
    temps = []
    for step, v, row in zip(range(0, 1001, 5), velocities, run.thermo, strict=True):
        assert row.step == step
        kinetic = 0.5 * 39.948 * (np.sum(v * v) - np.sum(v.sum(axis=0) ** 2) / 216)
        temps.append(2 * kinetic / (645 * 0.00831446261815324))
        assert row.kinetic_energy.to(kp.kJ_per_mol).value == pytest.approx(
            kinetic, abs=1e-10
        )
        assert row.temperature.to(kp.K).value == pytest.approx(temps[-1], abs=1e-10)
        assert math.isfinite(row.pressure.to(kp.Pa).value)
    assert temps[0] == pytest.approx(85)
    assert np.linalg.norm(velocities[-1].mean(axis=0)) > 1e-6
    assert run.temperature.value.to(kp.K).value == pytest.approx(np.mean(temps[41:]))
    with pytest.warns(RuntimeWarning, match="Uncertainty withheld"):
        diagnosis = run.diagnose("temperature", discard=41)
    assert diagnosis.mean.to(kp.K).value == pytest.approx(np.mean(temps[41:]))
    assert diagnosis.uncertainty is None


def test_native_bath_stride_and_clock(tmp_path: Path) -> None:
    pytest.importorskip("openmm")
    pytest.importorskip("MDAnalysis")
    sim = replace(argon(), ensemble=kp.NVT(90 * kp.K, kp.Thermostat(0.2 * kp.ps)), seed=71)
    with pytest.warns(RuntimeWarning, match="Too few data"):
        run = sim.run(100, kp.OpenMM.langevin_middle(every=25, directory=tmp_path))
    assert run.temperature.uncertainty is None
    meta = json.loads((tmp_path / "provenance.json").read_bytes())
    assert meta["noise_seed"] == 10071
    assert meta["friction_per_ps"] == 5
    assert run.thermo[0].temperature.to(kp.K).value == pytest.approx(90)
    frames = run.read_trajectory().frames
    assert [f.time.to(kp.ps).value for f in frames] == pytest.approx(
        [0, 0.05, 0.10, 0.15, 0.20]
    )
    assert len(frames[-1].positions) == 216
    assert [row.step for row in run.thermo] == [0, 25, 50, 75, 100]


def test_initial_virial_and_kinetic_convention(tmp_path: Path) -> None:
    pytest.importorskip("openmm")
    atoms = [
        kp.Atom("Ar", (x * kp.nm, 1 * kp.nm, 1 * kp.nm), 0 * kp.e, 39.948 * kp.g_per_mol)
        for x in (0.1, 1.7)
    ]
    system = kp.System.from_atoms(atoms, kp.Box.cubic(2 * kp.nm))
    sim = replace(argon(), system=system)
    with pytest.warns(RuntimeWarning, match="Too few data"):
        run = sim.run(1, kp.OpenMM.langevin_middle(directory=tmp_path))
    row = run.thermo[0]
    x = (0.3405 / 0.4) ** 6
    virial = 24 * 0.996 * x * (2 * x - 1)
    expected = (3 * 0.00831446261815324 * 85 + virial) * 1000 / (3 * 8e-27 * 6.02214076e23)
    # CPU pair distances use single precision. Scale the tolerance before
    # cancellation of the opposing kinetic and configurational pressures.
    scale = (
        (3 * 0.00831446261815324 * 85 + abs(virial)) * 1000 / (3 * 8e-27 * 6.02214076e23)
    )
    assert abs(row.pressure.to(kp.Pa).value - expected) < 1e-5 * scale
    assert row.temperature.to(kp.K).value == pytest.approx(85)
    with pytest.raises(ValueError, match="Too short"):
        run.diagnose("temperature")
