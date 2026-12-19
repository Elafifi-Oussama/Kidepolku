from dataclasses import replace
from typing import Any

import pytest

from kidepolku.ensembles import NPT, NVE, NVT, Barostat, Ensemble, Thermostat
from kidepolku.molecule import Atom, Molecule
from kidepolku.simulation import Simulation
from kidepolku.system import Box, System
from kidepolku.units import K, bar, e, fs, nm, ps


@pytest.mark.parametrize(
    "ensemble", [NVE(), NVT(300 * K), NPT(300 * K, 1 * bar, barostat=Barostat(1 * ps))]
)
def test_valid(simulation: Simulation, ensemble: Ensemble) -> None:
    report = replace(simulation, ensemble=ensemble).check()
    assert report.ok and report.status == "ok"
    assert {f.code for f in report.findings} == {
        "ensemble",
        "seed",
        "timestep",
        "charge",
        "overlap",
    }


@pytest.mark.parametrize(
    "ensemble,code",
    [
        (NVE(thermostat=Thermostat()), "nve.controls"),
        (NVE(barostat=Barostat()), "nve.controls"),
        (NVT(), "temperature"),
        (NVT(1 * nm), "temperature"),
        (NVT(0 * K), "temperature"),
        (NVT(-1 * K), "temperature"),
        (NVT(1 * K, thermostat=None), "thermostat"),
        (NVT(300 * K, pressure=1 * bar), "nvt.pressure"),
        (NVT(300 * K, barostat=Barostat()), "nvt.pressure"),
        (NVT(300 * K, Thermostat(-1 * ps)), "thermostat.coupling_time"),
        (NPT(300 * K), "pressure"),
        (NPT(300 * K, 1 * nm), "pressure"),
        (NPT(300 * K, 1 * bar, barostat=None), "barostat"),
        (NPT(300 * K, 1 * bar, fixed_volume=True), "npt.volume"),
        (NPT(300 * K, 1 * bar, barostat=Barostat(1 * nm)), "barostat.coupling_time"),
    ],
)
def test_invalid_ensemble(simulation: Simulation, ensemble: Ensemble, code: str) -> None:
    report = replace(simulation, ensemble=ensemble).check()
    assert not report.ok
    assert any(f.code == code and f.fix for f in report.findings)


@pytest.mark.parametrize(
    "key,value,code",
    [
        ("ensemble", "NVT", "ensemble"),
        ("timestep", 1 * nm, "timestep"),
        ("timestep", 0 * fs, "timestep"),
        ("timestep", -1 * fs, "timestep"),
        ("timestep", 0.5, "timestep"),
        ("seed", -1, "seed.invalid"),
        ("seed", True, "seed.invalid"),
        ("min_distance", 1 * fs, "min_distance"),
        ("min_distance", 0 * nm, "min_distance"),
        ("min_distance", 0.2 * nm, "overlap"),
    ],
)
def test_setup_errors(simulation: Simulation, key: str, value: Any, code: str) -> None:
    report = replace(simulation, **{key: value}).check()
    assert report.status == "error"
    assert any(f.code == code and f.severity == "error" and f.fix for f in report.findings)


def test_combined_warnings(simulation: Simulation) -> None:
    system = System([Molecule([Atom("Na", [0 * nm] * 3, 1 * e)])], Box.cubic(1 * nm))
    sim = replace(
        simulation,
        system=system,
        seed=None,
        timestep=0.01 * ps,
        ensemble=NPT(300 * K, -1 * bar),
    )
    report = sim.check()
    assert report.ok and report.status == "warning"
    assert {f.code for f in report.findings if f.severity == "warning" and f.fix} == {
        "charge.net",
        "seed.missing",
        "timestep.large",
        "pressure.range",
    }
    assert "10 fs" in str(report)
    assert replace(simulation, system=system, timestep=2 * fs).check().status == "warning"
    assert "timestep.large" in str(replace(simulation, timestep=2 * fs).check())


def test_missing_charge(simulation: Simulation) -> None:
    system = System([Molecule([Atom("He", [0 * nm] * 3)])], Box.cubic(1 * nm))
    assert "charge.unknown" in str(replace(simulation, system=system).check())
