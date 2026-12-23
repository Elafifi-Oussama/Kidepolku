"""Protein preflight without engine imports, plus an opt-in cached 1UBQ execution."""

import csv
import hashlib
import json
import math
import os
import random
import struct
from dataclasses import replace
from pathlib import Path
from typing import Any
from unittest.mock import Mock, patch

import pytest

from kidepolku import (
    NPT,
    NVT,
    TIP3P,
    Amber14,
    Barostat,
    K,
    OpenMM,
    ProteinSimulation,
    Result,
    Thermostat,
    bar,
    fs,
    kg,
    kJ_per_mol,
    m,
    ps,
)
from kidepolku._engine import estimate
from kidepolku.bio import Protein

VALIDATE = "kidepolku.openmm_backend.validate_source"
IMPORT = "kidepolku.openmm_backend.import_module"
BATH = NPT(300 * K, 1 * bar)


def study(protein: Protein) -> ProteinSimulation:
    return ProteinSimulation(
        protein=protein,
        force_field=Amber14(),
        water=TIP3P(),
        ensemble=BATH,
        timestep=2 * fs,
        seed=42,
        nvt_steps=25,
        reviewed=True,
    )


def test_review_does_not_certify_download() -> None:
    with patch(VALIDATE), patch(IMPORT) as loader:
        report = study(Mock(spec=Protein)).check()
        assert report.ok and report.status == "warning"
        loader.assert_not_called()


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("reviewed", False),
        ("water", "TIP4P-Ew"),
        ("force_field", "CHARMM36"),
        ("ensemble", NVT(300 * K)),
        ("ensemble", replace(BATH, fixed_volume=True)),
        ("ensemble", replace(BATH, pressure=1 * K)),
        ("ensemble", replace(BATH, pressure=0 * bar)),
        ("ensemble", replace(BATH, thermostat=Thermostat(1 * ps))),
        ("ensemble", replace(BATH, barostat=Barostat(1 * ps))),
        ("timestep", 2 * ps),
        ("timestep", 1 * K),
        ("timestep", 0 * fs),
        ("seed", 0),
        ("seed", 2**31 - 2),
        ("seed", True),
        ("nvt_steps", 0),
    ],
)
def test_incompatible_protocol_stops_before_execution(
    field: str, value: Any, tmp_path: Path
) -> None:
    sim = replace(study(Mock(spec=Protein)), **{field: value})
    directory = tmp_path / "run"
    with patch(VALIDATE), patch(IMPORT) as loader:
        assert not sim.check().ok
        with pytest.raises(ValueError):
            sim.run(steps=50, backend=OpenMM(directory=directory))
        loader.assert_not_called()
    assert not directory.exists()


@pytest.mark.parametrize("steps", [0, 20, 29])
def test_require_npt_barostat_and_reporting_intervals(steps: int, tmp_path: Path) -> None:
    with patch(VALIDATE), patch(IMPORT) as loader, pytest.raises(ValueError, match="25"):
        study(Mock(spec=Protein)).run(steps=steps, backend=OpenMM(directory=tmp_path))
    loader.assert_not_called()


def test_structure_errors_are_actionable() -> None:
    with patch(VALIDATE, side_effect=ValueError("alternate sites")):
        report = study(Mock(spec=Protein)).check()
        assert not report.ok and "alternate sites" in str(report)


def test_missing_openmm_installation(tmp_path: Path) -> None:
    with (
        patch(VALIDATE),
        patch(IMPORT, side_effect=ModuleNotFoundError("openmm")),
        pytest.raises(RuntimeError, match="openmm"),
    ):
        study(Mock(spec=Protein)).run(steps=50, backend=OpenMM(directory=tmp_path / "run"))


def test_preparation_does_not_change_python_random_stream_on_error(tmp_path: Path) -> None:
    sim = study(Mock(spec=Protein))
    before = random.getstate()
    with (
        patch(VALIDATE),
        patch(IMPORT),
        patch(
            "kidepolku.openmm_backend.prepare", side_effect=ValueError("ambiguous input")
        ),
        pytest.raises(ValueError, match="ambiguous input"),
    ):
        sim.run(steps=50, backend=OpenMM(directory=tmp_path))
    assert random.getstate() == before
    assert not (tmp_path / "provenance.json").exists()


def test_npt_estimator_discards_initial_fifth_and_short_tail() -> None:
    # Rows 13 through 62 yield five ten-sample blocks with means 17.5 through 57.5.
    result = estimate("Temperature", [float(i) for i in range(65)], K)
    assert result.value == 37.5 * K
    assert result.uncertainty is not None
    assert result.uncertainty.to(K).value == pytest.approx(math.sqrt(50))
    assert estimate("Temperature", [300.0] * 65, K).uncertainty is None
    assert estimate("Temperature", [299.0, 301.0], K).uncertainty is None
    with pytest.raises(ValueError):
        estimate("Temperature", [math.nan, 300.0], K)


@pytest.mark.skipif(
    os.environ.get("KIDEPOLKU_TEST_1UBQ") != "1",
    reason="Opt in with KIDEPOLKU_TEST_1UBQ=1 after caching 1UBQ",
)
def test_real_ubiquitin_in_water(tmp_path: Path) -> None:
    pytest.importorskip("openmm")
    pytest.importorskip("pdbfixer")
    protein = Protein.from_rcsb("1UBQ", offline=True)
    with pytest.warns(RuntimeWarning, match="Standard errors unavailable"):
        run = study(protein).run(steps=50, backend=OpenMM(directory=tmp_path / "run"))
    assert run.temperature.value.to(K).value > 0
    assert run.density.value.to(kg / m**3).value > 0
    assert math.isfinite(run.potential_energy.value.to(kJ_per_mol).value)
    assert math.isfinite(run.pressure.value.to(bar).value)
    assert len(run.results) == 6
    for result in run.results:
        assert isinstance(result, Result)
        assert result.uncertainty is None and result.uncertainty_note
    with run.trajectory.open("rb") as stream:
        _, signature, frames, first, stride = struct.unpack("<i4siii", stream.read(20))
    assert signature == b"CORD" and (frames, first, stride) == (10, 30, 5)
    with (run.directory / "npt.csv").open(newline="") as stream:
        samples = list(csv.DictReader(stream))
    assert [int(r["npt_step"]) for r in samples] == list(range(5, 51, 5))
    # Only the last eight samples of the NPT segment enter these estimates.
    for result, column in (
        (run.temperature, "K"),
        (run.pressure, "bar"),
        (run.density, "kg_m3"),
        (run.potential_energy, "potential_kJ_mol"),
    ):
        expected = sum(float(r[column]) for r in samples[2:]) / 8
        assert result.value.value == pytest.approx(expected)
    provenance = json.loads((run.directory / "provenance.json").read_text())
    assert provenance["seed"] == 42 and provenance["platform"] == "CPU"
    assert provenance["nvt_steps"] == 25 and provenance["npt_steps"] == 50
    assert provenance["minimization"]["status"] == run.minimization.status
    assert run.minimization.status.startswith("constrained_")
    assert run.minimization.constraints > 0
    assert provenance["preparation"]["sha256"] == protein.assets[0].sha256
    assert abs(provenance["preparation"]["net_charge_e"]) <= 1e-6
    assert provenance["preparation"]["sodium_ions"] > 0
    assert provenance["preparation"]["chloride_ions"] > 0
    hashes = provenance["sha256"]
    assert {"nvt.xml", "npt.xml", "integrator.xml", "solvated.pdb"} <= hashes.keys()
    assert hashes["input.pdb"] == protein.assets[0].sha256
    assert run.trajectory.name in hashes
    for name, digest in hashes.items():
        assert hashlib.sha256((run.directory / name).read_bytes()).hexdigest() == digest
