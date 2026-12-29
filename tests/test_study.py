"""One study file drives every engine without changing its scientific words."""

import json
import os
import re
import shutil
import subprocess
import sys
from importlib.util import find_spec
from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest

from kidepolku import NPT, NVT, K, MPa, Study, StudyError, _fluid, nm
from kidepolku._discovery import probe
from kidepolku.bio.complex import brd4_source
from kidepolku.cli import main
from kidepolku.study import TEMPLATES, StudyResult, StudyRun, from_quantum, job_script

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
        ({"atoms": "20"}, "Use more atoms"),
        ({"atoms": "2e2"}, "whole number"),
        ({"substance": "water"}, "Choose argon"),
        ({"model": "Vrabec"}, "Did you mean Vrabec-2006"),
        ({"ensemble": "NPT"}, "pressure: missing"),
        ({"pressure": "1 MPa"}, "only NPT controls pressure"),
        ({"time": "1.001 ps"}, "whole number of timesteps"),
        ({"time": "0.012 ps"}, "whole multiple of 10"),
        ({"equilibrate": "100 ps"}, "shorter than time"),
        ({"cores": "0"}, "cores"),
        ({"ensemble": "NVE", "coupling": "100 fs"}, "no thermostat"),
        ({"melt": "50 K", "equilibrate": "1 ps"}, "above the one of the study"),
        ({"melt": "300 K"}, "equilibrate: missing"),
        ({"melt": "300 K", "equilibrate": "1 ps", "engine": "OpenMM"}, "LAMMPS only"),
        ({"melt": "300 K", "equilibrate": "1 ps", "ensemble": "NVE"}, "no thermostat"),
    ],
)
def test_clear_errors(change: dict[str, Any], message: str) -> None:
    with pytest.raises(StudyError, match=message):
        Study.parse(FLUID, **change)


def test_shipped_files_are_valid() -> None:
    files = sorted((Path(__file__).parents[1] / "examples/studies").glob("*.study"))
    assert len(files) >= 5
    for path in files:
        try:
            study = Study.read(path)
        except StudyError as exc:
            # OpenFF is optional and AmberTools does not exist for Windows. Nothing else
            # may be missing, and the message has to say how to go on.
            assert path.name == "ethanol_water.study", path.name
            assert re.search(
                r"OpenFF is not installed. Run|AmberTools, which was not", str(exc)
            )
            continue
        if study.kind in ("fluid", "simulation") or study.electrons():
            assert study.check().ok, path.name
            # Files can be written for an engine that is not installed.
            named = study.words["engine"]
            first = "PySCF" if study.electrons() else "LAMMPS"
            engine = first if named == "all" else named
            assert engine == "OpenMM" or study.translate(engine).files
        elif study.kind not in ("solution", "protein"):
            assert study.quantum()
    assert set(TEMPLATES) == {
        "simulation",
        "fluid",
        "energy",
        "infrared",
        "solution",
        "protein",
    }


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
    record = json.loads((folder / "results.json").read_text())
    assert record["results"][0]["values"][0]["unit"] == "K" and not record["failures"]
    for name in ("provenance.json", "series.csv", "trajectory.xyz", "rdf.csv"):
        assert (result.directory / name).stat().st_size


@pytest.mark.skipif(
    not (shutil.which("lmp") and find_spec("openmm")), reason="Needs two engines"
)
def test_one_broken_engine_does_not_lose_the_others(tmp_path: Path) -> None:
    study = Study.parse(FLUID, engine="all", time="20 ps")
    with (
        patch.dict(os.environ, KIDEPOLKU_GMX="/no/such/gmx"),
        patch.object(Study, "engines", return_value=("LAMMPS", "OpenMM", "GROMACS")),
    ):
        run = study.run(output=tmp_path)
    assert [r.engine for r in run] == ["LAMMPS", "OpenMM"]
    assert run.failures[0][0] == "GROMACS" and "/no/such/gmx" in run.failures[0][1]
    assert "GROMACS · FAILED" in str(run)
    record = json.loads((run.directory / "results.json").read_text())
    assert record["failures"][0]["engine"] == "GROMACS"


def test_an_unknown_error_class_keeps_the_other_results(tmp_path: Path) -> None:
    class Strange(Exception):
        pass

    good = StudyResult("LAMMPS", tmp_path, (("temperature", 85 * K, None),))

    def fluid(name: str, *_: object) -> StudyResult:
        if name == "LAMMPS":
            return good
        raise Strange("Particle coordinate is NaN")

    study = Study.parse(FLUID, engine="all")
    with patch.object(Study, "_fluid", side_effect=fluid):
        with patch.object(Study, "engines", return_value=("OpenMM", "LAMMPS")):
            run = study.run(output=tmp_path)
        assert run.results == (good,)
        assert run.failures == (("OpenMM", "Strange: Particle coordinate is NaN"),)
        with pytest.raises(RuntimeError, match="OpenMM stopped. Particle"):
            Study.parse(FLUID, engine="OpenMM").run(output=tmp_path)


def test_comparison_uses_both_errors() -> None:
    def one(engine: str, value: float, error: float | None) -> StudyResult:
        u = error * K if error is not None else None
        return StudyResult(engine, Path(engine), (("temperature", value * K, u),))

    a, b = one("LAMMPS", 85.0, 0.3), one("OpenMM", 87.5, 0.4)
    run = StudyRun(Path("x"), (a, b, one("GROMACS", 99.0, None)))
    ((*names, z),) = run.comparison()
    assert names == ["temperature", "LAMMPS", "OpenMM"] and z == pytest.approx(-5)
    assert "Do not pool" in str(run)


def test_values_are_rounded_to_their_error() -> None:
    values = (
        ("temperature", 84.456164 * K, 0.4163 * K),
        ("pressure", 1234.5678 * MPa, 37.2 * MPa),
        ("energy", -199495.83 * K, None),
    )
    text = str(StudyResult("GROMACS", Path("x"), values))
    assert "84.46 ± 0.42 K" in text and "1235 ± 37 MPa" in text and "-199495.83 K" in text


def test_other_substances_and_pressure() -> None:
    study = Study(
        study="fluid",
        substance="methane",
        atoms=300,
        density="0.38 g/cm3",
        temperature="140 K",
        ensemble="NPT",
        pressure="100 bar",
        time="10 ps",
    )
    assert study.words["model"] == "Vrabec-2006"
    f = study.request()
    assert len(f.positions) == 300 and f.pressure == pytest.approx(10)
    assert f.density(f.side**3) == pytest.approx(0.38, rel=1e-12)
    ensemble = study.simulation().ensemble
    assert isinstance(ensemble, NPT) and ensemble.pressure is not None
    assert ensemble.pressure.to(MPa).value == pytest.approx(10)
    assert study.check().ok
    # A box this close to twice the cutoff cannot shrink during NPT.
    tight = Study.parse(study.text(), atoms=110)
    assert not tight.check().ok and "fluid.box" in str(tight.check())


@pytest.mark.skipif(not find_spec("openmm"), reason="mm")
def test_solution_study(tmp_path: Path) -> None:
    for module in ("rdkit", "openff.toolkit", "openff.interchange"):
        pytest.importorskip(module)
    from test_solution import compound

    study = Study.parse(TEMPLATES["solution"], time="0.5 ps", concentration="0.2 mol/L")
    with patch("kidepolku.bio.Ligand.from_pubchem", return_value=compound(tmp_path / "c")):
        assert "PubChem 2519" in str(study.check())
        (result,) = study.run(output=tmp_path / "out")
    assert 100 < result["temperature"].value < 500
    assert any("waters" in n for n in result.notes)
    with pytest.raises(StudyError, match="kidepolku search caffeine"):
        Study.parse(TEMPLATES["solution"], compound="caffeine")


@pytest.mark.skipif(not find_spec("openmm"), reason="mm")
def test_protein_study_waits_for_the_review(tmp_path: Path) -> None:
    pytest.importorskip("pdbfixer")
    lines = brd4_source().splitlines()
    chain = [x for x in lines if x[:6] == b"ATOM  " and 42 <= int(x[22:26]) <= 45]
    (tmp_path / "protein.pdb").write_bytes(b"\n".join(chain) + b"\nEND\n")
    (tmp_path / "p.study").write_text(TEMPLATES["protein"])
    short = dict(warmup="0.01 ps", time="0.05 ps", salt="0 mol/L")
    with pytest.raises(StudyError, match="rebuild: 1 heavy atoms? (is|are) missing"):
        Study.read(tmp_path / "p.study", **short).check()
    study = Study.read(tmp_path / "p.study", **short, rebuild="yes")
    report = study.check()
    assert not report.ok and "set reviewed: yes" in str(report)
    with pytest.raises(StudyError, match="Fix the study"):
        study.run(output=tmp_path / "out")
    assert not (tmp_path / "out").exists()
    approved = Study.read(tmp_path / "p.study", **short, rebuild="yes", reviewed="yes")
    (result,) = approved.run(output=tmp_path / "out")
    assert result["temperature"].value > 0 and "no claim" in result.notes[0]


@pytest.mark.skipif(not find_spec("pyscf"), reason="pyscf")
def test_infrared_study(tmp_path: Path) -> None:
    (result,) = Study.parse(TEMPLATES["infrared"]).run(output=tmp_path)
    names = [n for n, _, _ in result.values]
    assert names[2:] == [
        *(f"mode {i}" for i in (1, 2, 3)),
        *(f"intensity {i}" for i in (1, 2, 3)),
    ]


@pytest.mark.skipif(not find_spec("tblite"), reason="tblite")
def test_geometry_survives_the_handoff(tmp_path: Path) -> None:
    study = Study(study="energy", molecule="water", method="GFN2-xTB", engine="TBLite")
    moved = Study.parse(from_quantum(study.quantum(), "point", "TBLite").text())
    assert moved.quantum().centers == study.quantum().centers
    a, b = (s.run(output=tmp_path)[0] for s in (study, moved))
    assert a["total energy"] == b["total energy"]


def test_job_script() -> None:
    script = job_script("a.study", account="project_1", partition="small", time="01:00:00")
    assert "srun --cpus-per-task=1 kidepolku run a.study" in script
    assert "DRY RUN" not in script
    wide = job_script(
        "a.study", account="project_1", partition="small", time="01:00:00", cores=8
    )
    assert "#SBATCH --cpus-per-task=8" in wide and "srun --cpus-per-task=8" in wide
    with pytest.raises(StudyError):
        job_script("a;rm.study", account="project_1", partition="small", time="01:00:00")
    with pytest.raises(StudyError):
        job_script("a.study", account="x\ny", partition="small", time="01:00:00")


def test_command_line(tmp_path: Path) -> None:
    def call(*args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [sys.executable, "-m", "kidepolku", *args],
            cwd=tmp_path,
            capture_output=True,
            text=True,
        )

    assert call("new", "fluid", "a.study").returncode == 0
    assert call("new", "fluid", "a.study").returncode == 2
    done = call("run", "a.study", "--check", "--engine", "LAMMPS")
    assert done.returncode == 0 and "[OK] overlap" in done.stdout
    assert call("job", "a.study", "--account", "project_1").returncode == 0
    if os.name != "nt":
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


def test_translate_command(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    path = tmp_path / "h2.study"
    path.write_text(
        "study: energy\nmethod: PBE\nbasis: def2-SVP\ngeometry: nm\n  H 0 0 0\n  H 0 0 0.074\n"
    )
    with patch.object(sys, "argv", ["kidepolku", "translate", str(path)]):
        assert main() == 0
    shown = capsys.readouterr().out
    assert "xc xpbe96 cpbe96" in shown and "dft.RKS" in shown
    assert (tmp_path / "h2.native" / "Psi4" / "input.dat").is_file()
    path.write_text(FLUID)
    with patch.object(
        sys, "argv", ["kidepolku", "translate", str(path), "--engine", "OpenMM"]
    ):
        assert main() == 1
    for words in (["words", "cutoff", "--lang", "ar"], ["words", "--kind", "protein"]):
        with patch.object(sys, "argv", ["kidepolku", *words]):
            assert main() == 0
    with patch.object(sys, "argv", ["kidepolku", "words", "cutof"]):
        assert main() == 2
    assert "Did you mean cutoff" in capsys.readouterr().err


def test_first_comment_names_the_saved_study(tmp_path: Path) -> None:
    text = "# Ethanol in water\n" + TEMPLATES["energy"].split("\n", 1)[1]
    study = Study.parse(text)
    assert study.title == "Ethanol in water"
    assert "Ethanol" not in study.text()
    assert Study.parse(study.text()).title == ""
    assert Study.parse(TEMPLATES["energy"]).title == ""


def test_melting_comes_before_the_study_and_stays_out_of_it() -> None:
    study = Study.parse(FLUID, melt="300 K", equilibrate="1 ps", engine="LAMMPS")
    plain = Study.parse(FLUID, equilibrate="1 ps", engine="LAMMPS")
    fluid = study.request()
    deck = _fluid.lammps_files(fluid)["in.lammps"]
    melt, rest = deck.split("log log.lammps append\n")
    assert fluid.melt == (300.0, 500) and melt.count("run 500") == 2
    assert (
        "nvt temp 300 300 100" in melt and "dump" not in melt and "reset_timestep 0" in melt
    )
    assert (
        rest == _fluid.lammps_files(plain.request())["in.lammps"].split("timestep 2\n")[1]
    )
    fast, slow = (
        sum(x * x for v in f.velocities() for x in v) for f in (fluid, plain.request())
    )
    assert fast / slow == pytest.approx(300 / fluid.temperature)
    lines = {e.word: e.native for e in study.translate("LAMMPS").ledger}
    assert lines["melt"].startswith("# Melt at 300 K") and "300" not in lines["temperature"]
    assert set(Study.parse(study.text(), engine="all").left_out()) == {"OpenMM", "GROMACS"}


@pytest.mark.skipif(not shutil.which("lmp"), reason="lmp")
def test_a_melted_fluid_runs_at_the_temperature_of_the_study(tmp_path: Path) -> None:
    study = Study.parse(
        FLUID, melt="300 K", equilibrate="4 ps", time="12 ps", engine="LAMMPS"
    )
    run = _fluid.run_lammps(study.request(), tmp_path)
    late = run.series.temperature[len(run.series.temperature) // 3 :]
    assert run.series.step[0] == 0 and run.series.step[-1] == run.fluid.steps
    assert sum(late) / len(late) == pytest.approx(study.request().temperature, rel=0.05)
    assert (tmp_path / "melt.log").is_file()
