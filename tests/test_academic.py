import hashlib
import json
from dataclasses import replace
from pathlib import Path

import pytest

from kidepolku.academic import Citation, Hypothesis, Question, Result
from kidepolku.experiment import Experiment
from kidepolku.simulation import Simulation
from kidepolku.units import Pa, Quantity, bar, nm


def test_research_record(simulation: Simulation) -> None:
    exp = Experiment(
        Question("What is the nominal number density?"),
        Hypothesis("The geometry fixes it."),
        simulation,
    )
    info = simulation.system.inspect()
    result = Result(
        "Input density",
        info.density,
        0 * info.density.unit,
        "Computed from the fixed inputs only.",
    )
    exp.add_result(result)
    exp.add_result(result)
    exp.add_claim("The input density follows from N/V.", evidence=[result])
    exp.add_citation(Citation("10.1021/j100308a038", "SPC/E"))
    assert exp.seed == 42 and len(exp.results) == 1
    assert exp.check().status == "ok"
    draft = exp.to_paper_draft()
    for part in (
        "## Methods",
        "## Results",
        "## Claims",
        "## References",
        "(R1)",
        "https://doi.org/10.1021/j100308a038",
        "NVT",
        "300 K",
        "seed 42",
        "has not run",
    ):
        assert part in draft
    assert "Unsupported" not in draft


def test_unit_conversion() -> None:
    r = Result("Parser fixture", 1 * bar, 500 * Pa)
    assert r.unit == bar and r.check().ok
    assert "0.005 bar" in str(r)
    assert Result("x", 1 * bar, 0 * Pa).check().status == "warning"


@pytest.mark.parametrize("sigma", [None, -1 * Pa, 1 * nm])
def test_bad_uncertainty(simulation: Simulation, sigma: Quantity | None) -> None:
    exp = Experiment("Question", "Hypothesis", simulation)
    result = Result("Parser fixture", 1 * bar, sigma)
    exp.add_result(result)
    exp.add_claim("Incomplete data", evidence=[result])
    report = exp.check()
    assert not report.ok and "uncertainty" in str(report)
    assert "claim.incomplete" in str(report)
    assert "Unsupported" in exp.to_paper_draft()


def test_evidence_identity_and_seed(simulation: Simulation) -> None:
    exp = Experiment("", " ", simulation, seed=5)
    result = Result("Test", 1 * bar, 1 * Pa)
    exp.add_result(result)
    exp.add_claim("No evidence")
    exp.add_claim("Evidence from another experiment", [replace(result)])
    exp.add_citation(Citation("10.bad/suffix"))
    errors = {f.code for f in exp.check().findings if f.severity == "error"}
    assert errors == {
        "question",
        "hypothesis",
        "seed.mismatch",
        "claim.unsupported",
        "claim.unregistered",
        "citation.doi",
    }
    assert "Review required" in exp.to_paper_draft()


def test_setup_errors_propagate(simulation: Simulation) -> None:
    exp = Experiment("Q", "H", replace(simulation, timestep=1 * nm))
    assert not exp.check().ok
    assert "No results recorded." in exp.to_paper_draft()


@pytest.mark.parametrize(
    "doi",
    [
        "",
        "10.1234/",
        "10.1234/a b",
        "10.1234/x\n",
        "11.1234/abc",
        "https://doi.org/10.1234/a",
    ],
)
def test_doi(doi: str) -> None:
    assert not Citation(doi).check().ok


def test_research_export(simulation: Simulation, tmp_path: Path) -> None:
    exp = Experiment("unpublished question", "unpublished hypothesis", simulation)
    record = tmp_path / "research.json"
    r = Result("private label", 1 * bar, 500 * Pa)
    exp.add_result(r)
    exp.add_claim("private claim", [r])
    plan = simulation.run(100)
    exp.export_provenance(record, plan=plan)
    text = record.read_text()
    assert "private" not in text and "unpublished" not in text
    data = json.loads(text)["research"]
    assert data["draft_sha256"] == hashlib.sha256(exp.to_paper_draft().encode()).hexdigest()
    assert data["results"][0]["uncertainty"] == 0.005
    assert data["results"][0]["unit"]["power_of_ten"] == 5
    assert data["claims"] == [{"id": "C1", "evidence": ["R1"]}]
    with pytest.raises(ValueError, match="different simulation"):
        exp.export_provenance(record, replace(simulation, seed=5).run(100))
    exp.add_claim("another claim")
    with pytest.raises(ValueError, match="claim.unsupported"):
        exp.export_provenance(record, plan)
    assert record.read_text() == text
