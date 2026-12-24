"""Engine-first tools, missing dependencies and local startup evidence."""

import csv
import hashlib
import io
import json
from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest

from kidepolku import engines
from kidepolku.studio._engines import engine_inventory
from kidepolku.studio._server import Session


def test_discovery_lists_missing_providers_and_separates_water() -> None:
    with (
        patch("kidepolku._discovery.shutil.which", return_value=None),
        patch("kidepolku._discovery.find_spec", return_value=None),
        patch("kidepolku.studio._science.version", return_value="wrong"),
        patch("subprocess.Popen", side_effect=AssertionError("No subprocess on discovery")),
    ):
        result = engine_inventory()
    assert set(result["engines"]) == {i.name for i in engines()} | {"Vina"}
    assert not result["engines"]["OpenMM"]["detected"]
    assert not result["engines"]["GROMACS"]["detected"]
    assert "gmx" in result["providers"]["GROMACS"]["reason"]
    assert "openff-interchange" in result["providers"]["OpenMM"]["reason"]
    assert "GFN2-xTB" in result["providers"]["XTB"]["models"]
    with (
        patch("kidepolku._discovery.shutil.which", return_value="gmx"),
        patch("kidepolku.studio._science.version", return_value="wrong"),
    ):
        result = engine_inventory()
    assert result["engines"]["GROMACS"]["detected"]
    assert "openff-toolkit" in result["providers"]["GROMACS"]["reason"]


@pytest.mark.parametrize(
    "request_data",
    [
        {},
        {"engine": "OpenMM"},
        {"engine": "OpenMM", "confirmed": 1},
        {"engine": "GROMACS", "confirmed": False},
        {"engine": "LAMMPS", "confirmed": True, "steps": 10000},
        {"engine": "ORCA", "confirmed": True},
        {"engine": "OpenMM", "confirmed": True, "path": "here"},
        {"engine": [], "confirmed": True},
    ],
)
def test_check_requires_fixed_consent(tmp_path: Path, request_data: dict[str, Any]) -> None:
    session = Session(tmp_path, None, True)
    with pytest.raises(ValueError, match="Confirm"):
        session.dispatch("argon-check", request_data)
    assert not (tmp_path / "engine-checks").exists()


def test_refuse_missing_or_busy_without_writing(tmp_path: Path) -> None:
    session = Session(tmp_path, None, True)
    data = dict(engine="GROMACS", confirmed=True)
    with session.dock_lock, pytest.raises(ValueError, match="Wait"):
        session.dispatch("argon-check", data)
    with (
        patch("kidepolku._discovery.shutil.which", return_value=None),
        pytest.raises(ValueError, match="gmx"),
    ):
        session.dispatch("argon-check", data)
    with pytest.raises(ValueError):
        session.dispatch("engine-inventory", {"command": "lmp"})
    assert not (tmp_path / "engine-checks").exists()


@pytest.mark.parametrize("engine", ["GROMACS", "OpenMM", "LAMMPS"])
def test_real_shared_argon_check(tmp_path: Path, engine: str) -> None:
    if not next(i.detected for i in engines() if i.name == engine):
        pytest.skip("Optional " + engine)
    session = Session(tmp_path, None, True)
    result = session.dispatch("argon-check", dict(engine=engine, confirmed=True))
    assert result["engine"] == engine and result["steps"] == 100
    records = list(csv.DictReader(io.StringIO(result["csv"])))
    assert len(records) == 101 and float(records[-1]["time_ps"]) == pytest.approx(0.1)
    assert float(records[0]["temperature_K"]) == pytest.approx(85, abs=0.001)
    # Independent shell sum for 6^3 sites, using only neighbours inside the cutoff.
    spacing = 2.2 / 6
    potential = 0.0
    for i in range(-2, 3):
        for j in range(-2, 3):
            for k in range(-2, 3):
                r = spacing * (i * i + j * j + k * k) ** 0.5
                if 0 < r < 0.85125:
                    x = (0.3405 / r) ** 6
                    potential += (
                        108 * 4 * 0.996 * (x * x - x - ((1 / 2.5) ** 12 - (1 / 2.5) ** 6))
                    )
    assert float(records[0]["potential_kJ_mol"]) == pytest.approx(potential, abs=0.005)
    assert float(records[0]["pressure_MPa"]) == pytest.approx(12.69681, abs=0.002)
    assert float(records[-1]["temperature_K"]) == result["final_K"]
    assert abs(result["change_kJ_mol"]) < 0.01
    root = tmp_path / result["folder"]
    assert (
        result["provenance_sha256"]
        == hashlib.sha256((root / "provenance.json").read_bytes()).hexdigest()
    )
    assert json.loads((root / "check.json").read_bytes()) == result
    if engine in ("GROMACS", "LAMMPS"):
        preview = session.dispatch("argon-inputs", dict(engine=engine))
        for filename, text in preview["files"].items():
            assert (root / filename).read_text(encoding="ascii") == text
    assert not session.runs


@pytest.mark.parametrize(
    "engine,files",
    [
        ("GROMACS", {"run.mdp", "system.gro", "system.top"}),
        ("LAMMPS", {"in.lammps", "system.data"}),
    ],
)
def test_input_preview_needs_no_engine(
    tmp_path: Path, engine: str, files: set[str]
) -> None:
    session = Session(tmp_path, None, True)
    with (
        patch("subprocess.Popen", side_effect=AssertionError("Unexpected launch")),
        patch("shutil.which", return_value=None),
    ):
        result = session.dispatch("argon-inputs", dict(engine=engine))
        assert result == session.dispatch("argon-inputs", dict(engine=engine))
    assert set(result["files"]) == files
    if engine == "GROMACS":
        assert "nsteps = 100" in result["files"]["run.mdp"]
        assert int(result["files"]["system.gro"].splitlines()[1]) == 216
    else:
        assert "run 100" in result["files"]["in.lammps"]
        assert "216 atoms" in result["files"]["system.data"]
    assert not (tmp_path / "engine-checks").exists()
    with pytest.raises(ValueError):
        session.dispatch("argon-inputs", dict(engine=engine, path="untrusted"))
    with pytest.raises(ValueError):
        session.dispatch("argon-inputs", dict(engine="OpenMM"))


def test_portable_installer_refuses_corrupt_or_duplicate_copy(tmp_path: Path) -> None:
    import runpy

    script = Path(__file__).parents[1] / "developer" / "windows" / "install_openmm.py"
    ns = runpy.run_path(str(script))
    runtime = tmp_path / "runtime"
    runtime.mkdir()
    target = runtime / "optional-openmm"
    (tmp_path / ns["WHEEL"]).write_bytes(b"corrupt")
    with patch(
        "urllib.request.urlopen", side_effect=AssertionError("Unexpected network request")
    ):
        with pytest.raises(ValueError, match="SHA-256"):
            ns["install"](runtime)
        assert not target.exists()
        target.mkdir()
        (target / "file.txt").write_text("keep")
        with pytest.raises(FileExistsError):
            ns["install"](runtime)
        assert (target / "file.txt").read_text() == "keep"
