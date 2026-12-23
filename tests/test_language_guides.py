"""Run both guides in isolated directories without contacting data providers."""

import json
import re
import runpy
import shutil
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import LAMMPSPlan, LennardJones, nm


@pytest.fixture(params=["LANGUAGE_GUIDE.md", "LANGUAGE_GUIDE_AR.md"])
def guide(
    request: pytest.FixtureRequest, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> dict[str, object]:
    source = Path(__file__).parents[1] / "docs" / request.param
    blocks = re.findall(
        r"^```python\n(.*?)^```$", source.read_text(encoding="utf-8"), re.S | re.M
    )
    script = tmp_path / "guide.py"
    script.write_text("\n".join(blocks), encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    return runpy.run_path(str(script))


def test_guide_plan(guide: dict[str, object]) -> None:
    plan = guide["plan"]
    variant = guide["variant"]
    assert isinstance(plan, LAMMPSPlan) and plan.report.status == "ok"
    assert isinstance(variant, LennardJones) and variant.cutoff == 0.9 * nm
    assert {p.name for p in plan.directory.iterdir()} == {
        "in.lammps",
        "system.data",
        "provenance.json",
    }
    assert "216 atoms" in (plan.directory / "system.data").read_text()
    assert "run 20000" in (plan.directory / "in.lammps").read_text()


def test_guide_trajectory(guide: dict[str, object]) -> None:
    pytest.importorskip("MDAnalysis")
    read = guide["read_two_frames"]
    assert callable(read)
    trace = read(Path(__file__).parent / "fixtures" / "trajectory")
    assert trace.frame_indices == (0, 1)
    assert trace.frames[1].time.value == 0.01


def test_guide_offline_calls(guide: dict[str, object]) -> None:
    inspect_records = guide["inspect_records"]
    assert callable(inspect_records)
    with (
        patch.object(guide["Protein"], "from_rcsb", autospec=True) as rcsb,
        patch.object(guide["Protein"], "from_alphafold", autospec=True) as alphafold,
        patch.object(guide["UniProt"], "fetch", autospec=True) as uniprot,
        patch.object(guide["Ligand"], "from_pubchem", autospec=True) as pubchem,
    ):
        inspect_records(offline=True)
        rcsb.assert_called_once_with("1UBQ", offline=True)
        alphafold.assert_called_once_with("P0CG48", offline=True)
        uniprot.assert_called_once_with("P0CG48", offline=True)
        pubchem.assert_called_once_with("caffeine", offline=True)


@pytest.mark.skipif(shutil.which("lmp") is None, reason="Optional local lmp not installed")
def test_guide_measure(guide: dict[str, object], monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    measure = guide["measure"]
    assert callable(measure)
    study = json.loads(measure().read_text(encoding="utf-8"))
    assert study["mode"] == "local-execution"
    research = study["research"]
    assert research["claims"] == [{"id": "C1", "evidence": ["R1"]}]
    assert research["results"][0]["observable"] == "Temperature"
    assert research["results"][0]["uncertainty"] > 0


def test_guide_alignment(guide: dict[str, object]) -> None:
    pytest.importorskip("MDAnalysis")
    align = guide["align_example"]
    assert callable(align)
    result = align(Path(__file__).parent / "fixtures" / "trajectory")
    assert result.alignments[0].selection.indices == (0, 1, 2, 3)
    assert [v.to(nm).value for v in result.frames[1].positions[5]] == pytest.approx(
        [0.5, 0.5, 0.7], rel=0, abs=1e-12
    )


def test_guide_pressure_review(guide: dict[str, object], tmp_path: Path) -> None:
    from kidepolku import MPa, fs

    review = guide["review_pressure"]
    assert callable(review)
    log = tmp_path / "log.lammps"
    log.write_text(
        "units real\nthermo_modify norm no\nStep Temp Press PotEng KinEng TotEng\n"
        + "".join(f"{i * 10} 85 {i} -10 1 -9\n" for i in range(200))
        + "Loop time of 1\n"
    )
    with pytest.warns(RuntimeWarning, match="drift"):
        report = review(log, discard=20)
    assert report.interval == 20 * fs
    assert report.window.start == 20 and report.window.stop == 200
    assert report.mean.unit == MPa and report.uncertainty is None


def test_guide_rmsd(guide: dict[str, object]) -> None:
    pytest.importorskip("MDAnalysis")
    calculate = guide["backbone_rmsd"]
    assert callable(calculate)
    with pytest.warns(RuntimeWarning, match="Too short"):
        result = calculate(Path(__file__).parent / "fixtures" / "trajectory")
    assert result.summary is None
    assert [v.to(nm).value for v in result.values] == pytest.approx(
        [0, 0, 0, 0.129559896, 0.050992009], rel=0, abs=1e-9
    )


@pytest.mark.skipif(shutil.which("lmp") is None, reason="Optional local lmp not installed")
def test_guide_replicas(
    guide: dict[str, object], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from dataclasses import replace
    from statistics import fmean, stdev

    from kidepolku import LAMMPS, MPa, Simulation

    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    review = guide["review_replicas"]
    sim = guide["simulation"]
    assert isinstance(sim, Simulation) and callable(review)
    folders = []
    means = []
    for seed in (41, 42, 43):
        folder = tmp_path / f"argon-{seed}"
        run = replace(sim, seed=seed).run(steps=10000, backend=LAMMPS(directory=folder))
        means.append(
            fmean(row.pressure.to(MPa).value for row in run.thermo if row.step >= 2000)
        )
        folders.append(folder)
    path = tmp_path / "replicas.json"
    with pytest.warns(RuntimeWarning) as alerts:
        result = review(folders, path)
    assert any("Few replicas" in str(w.message) for w in alerts)
    assert result.mean.value == pytest.approx(fmean(means))
    assert result.sem.value == pytest.approx(stdev(means) / 3**0.5)
    assert result.mean.unit == result.sem.unit == MPa
    assert [r.seed for r in result.replicas] == [41, 42, 43]
    assert all(len(r.values) == 801 for r in result.replicas)
    assert json.loads(path.read_text())["count"] == 3


def test_guide_altloc(guide: dict[str, object]) -> None:
    review = guide["review_altloc"]
    choose = guide["choose_sites"]
    assert callable(review) and callable(choose)
    path = Path(__file__).parent / "fixtures" / "trajectory" / "altloc.pdb"
    structure = review(path)
    assert len(structure.alternates) == 8
    selected, restored = choose(structure, {"A:7": "B", "A:7:B": "A"})
    assert len(selected.sites) == 13
    assert restored == b"".join(
        row
        for row in path.read_bytes().splitlines(True)
        if row.startswith((b"ATOM  ", b"HETATM"))
    )


def test_guide_topology(guide: dict[str, object], tmp_path: Path) -> None:
    inspect = guide["inspect_topology"]
    assert callable(inspect)
    path = Path(__file__).parent / "fixtures" / "topology" / "linear4.json"
    output = tmp_path / "copy.json"
    topology = inspect(path, output)
    assert topology.counts == {"atoms": 4, "bonds": 3, "angles": 2, "torsions": 1}
    assert [a.id for a in topology.atoms] == [31, 7, 92, 14]
    assert json.loads(output.read_bytes()) == json.loads(path.read_bytes())
