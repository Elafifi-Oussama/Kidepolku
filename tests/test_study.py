"""One study file drives every engine without changing its scientific words."""

import json
import os
import shutil
import subprocess
from importlib.util import find_spec
from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest

from kidepolku import NVT, K, Study, StudyError, nm
from kidepolku._discovery import probe
from kidepolku.study import TEMPLATES, from_quantum, job_script

FLUID = TEMPLATES["fluid"]
ENGINES = [
    pytest.param("LAMMPS", marks=pytest.mark.skipif(not shutil.which("lmp"), reason="lmp")),
    pytest.param("OpenMM", marks=pytest.mark.skipif(not find_spec("openmm"), reason="mm")),
    pytest.param(
        "GROMACS", marks=pytest.mark.skipif(not shutil.which("gmx"), reason="gmx")
    ),
]


def test_words_and_units() -> None:
    study = Study.parse(FLUID, temperature="90 K", engine="gromacs")
    assert study.words["engine"] == "GROMACS"
    simulation = study.simulation()
    assert isinstance(simulation.ensemble, NVT)
    assert simulation.ensemble.temperature == 90 * K
    # Recover the requested density from the cell, with 1 g/mol per site in 1e-21 cm3.
    edge = simulation.system.box.x.to(nm).value
    assert 216 * 39.948 / 602.214076 / edge**3 == pytest.approx(1.35, rel=1e-12)
    again = Study.parse(study.text())
    assert again.words == study.words


@pytest.mark.parametrize(
    "change, message",
    [
        ({"temprature": "90 K"}, "Did you mean temperature"),
        ({"engine": "gromcas"}, "Did you mean GROMACS"),
        ({"temperature": "90"}, "number and its unit"),
        ({"temperature": "90 fs"}, "Incompatible units"),
        ({"temperature": "-1 K"}, "positive"),
        ({"atoms": "200"}, "216"),
        ({"substance": "water"}, "Choose argon"),
        ({"ensemble": "NVE", "coupling": "100 fs"}, "no thermostat"),
    ],
)
def test_clear_errors(change: dict[str, Any], message: str) -> None:
    with pytest.raises(StudyError, match=message):
        Study.parse(FLUID, **change)


def test_text_errors() -> None:
    with pytest.raises(StudyError, match="Line 2: write"):
        Study.parse("study: fluid\nargon\n")
    with pytest.raises(StudyError, match="appears twice"):
        Study.parse("study: fluid\nstudy: energy\n")
    with pytest.raises(StudyError, match="Line 3: write an element"):
        Study.parse("study: energy\ngeometry: nm\n  H 0 0\n")
    with pytest.raises(StudyError, match="has its own basis"):
        Study.parse(TEMPLATES["energy"], method="GFN2-xTB").quantum()
    assert Study.parse(TEMPLATES["energy"], method="GFN2-xTB", basis="").quantum()


@pytest.mark.parametrize("engine", ENGINES)
@pytest.mark.parametrize("ensemble", ["NVT", "NVE"])
def test_same_words_on_each_engine(engine: str, ensemble: str, tmp_path: Path) -> None:
    study = Study.parse(FLUID, engine=engine, time="0.4 ps", ensemble=ensemble)
    # A thread count inherited from a cluster job must not stop GROMACS.
    with patch.dict(os.environ, OMP_NUM_THREADS="4"):
        (result,) = study.run(output=tmp_path)
    assert result.engine == engine
    assert 40 < result["temperature"].value < 130
    folder = tmp_path / "001"
    assert Study.read(folder / "request.study").words == study.words
    (row,) = json.loads((folder / "results.json").read_text())
    assert (
        row["values"][0]["unit"] == "K" and (result.directory / "provenance.json").is_file()
    )


@pytest.mark.skipif(not find_spec("tblite"), reason="tblite")
def test_geometry_survives_the_handoff(tmp_path: Path) -> None:
    study = Study(study="energy", molecule="water", method="GFN2-xTB", engine="TBLite")
    moved = Study.parse(from_quantum(study.quantum(), "point", "TBLite").text())
    assert moved.quantum().centers == study.quantum().centers
    a, b = (s.run(output=tmp_path)[0] for s in (study, moved))
    assert a["total energy"] == b["total energy"]


def test_job_script() -> None:
    script = job_script("a.study", account="project_1", partition="small", time="01:00:00")
    assert "srun kidepolku run a.study" in script and "DRY RUN" not in script
    with pytest.raises(StudyError):
        job_script("a;rm.study", account="project_1", partition="small", time="01:00:00")
    with pytest.raises(StudyError):
        job_script("a.study", account="x\ny", partition="small", time="01:00:00")


def test_command_line(tmp_path: Path) -> None:
    def call(*args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            ["kidepolku", *args], cwd=tmp_path, capture_output=True, text=True
        )

    assert call("new", "fluid", "a.study").returncode == 0
    assert call("new", "fluid", "a.study").returncode == 2
    done = call("run", "a.study", "--check", "--engine", "LAMMPS")
    assert done.returncode == 0 and "[OK] overlap" in done.stdout
    assert call("job", "a.study", "--account", "project_1").returncode == 0
    subprocess.run(["bash", "-n", "a.sbatch"], cwd=tmp_path, check=True)
    wrong = call("run", "a.study", "--set", "temprature=1 K")
    assert wrong.returncode == 2 and "Did you mean temperature" in wrong.stderr


@pytest.mark.skipif(os.name == "nt", reason="POSIX script")
def test_broken_engine_is_reported(tmp_path: Path) -> None:
    fake = tmp_path / "lmp"
    fake.write_text("#!/bin/sh\necho 'missing library' >&2\nexit 127\n")
    fake.chmod(0o755)
    with patch.dict(os.environ, PATH=f"{tmp_path}{os.pathsep}{os.environ['PATH']}"):
        line = next(x for x in probe().splitlines() if x.startswith("LAMMPS"))
    assert "BROKEN" in line and "missing library" in line
