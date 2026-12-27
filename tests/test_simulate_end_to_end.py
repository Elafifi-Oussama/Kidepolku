"""Take real PubChem records from the dialog to the engines. Needs the whole language."""

import json
import re
from pathlib import Path
from typing import Any

import pytest

from kidepolku._build import SETUP_WORDS

pytest.importorskip("rdkit")
pytest.importorskip("openff.toolkit", reason="needs OpenFF")
pytestmark = pytest.mark.skipif(
    "padding" not in SETUP_WORDS, reason="the study language does not know padding yet"
)

from kidepolku.studio._language import LanguageStudies  # noqa: E402
from kidepolku.studio._simulate import Simulate  # noqa: E402

LIVE = Path(__file__).parent / "fixtures/compounds/pubchem-2026-12-27.json"
RECORDS = {
    r["CID"]: r for r in json.loads(LIVE.read_bytes())["PropertyTable"]["Properties"]
}
S_FORM = "CC(C)Cc1ccc([C@H](C)C(=O)O)cc1"
MEDIUM = dict(
    water="TIP3P",
    neutralize=True,
    salt=0.0,
    padding=1.0,
    temperature=300,
    pressure=1,
    time=20,
    engine="all",
)
CASES = [
    (2244, {"protonation": "pH 7"}, "aspirin", 1),
    (517045, {}, "acetate", 0),
    (2519, {}, "caffeine", 0),
    (3672, {"stereo": S_FORM, "protonation": "pH 7"}, "ibuprofen", 1),
    (750, {"protonation": "pH 7"}, "glycine", 0),
]


@pytest.fixture
def desk(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Simulate:
    monkeypatch.setattr("kidepolku._compound_fields.amber_tools", lambda: False)
    return Simulate(LanguageStudies(tmp_path, True), tmp_path / "cache", True)


def study(
    desk: Simulate, cid: int, choices: dict[str, Any], **medium: Any
) -> dict[str, Any]:
    row = RECORDS[cid]
    source = dict(database="SMILES", smiles=row["SMILES"], name=row["Title"])
    found = desk.dispatch("simulate-open", dict(source=source), {})
    found = desk.dispatch(
        "simulate-review", dict(ticket=found["ticket"], choices=choices), {}
    )
    assert found["ok"], found["record"]["problems"]
    return desk.dispatch(
        "simulate-study", dict(ticket=found["ticket"], medium=MEDIUM | medium), {}
    )


@pytest.mark.parametrize(("cid", "choices", "name", "sodium"), CASES)
def test_a_record_becomes_a_study_without_errors(
    desk: Simulate, cid: int, choices: dict[str, Any], name: str, sodium: int
) -> None:
    done = study(desk, cid, choices)
    check = done["check"]
    assert [f for f in check["findings"] if f["severity"] == "error"] == []
    assert f"molecule {name}: 1" in done["text"]
    assert len(re.findall("added-sodium|molecule sodium", done["text"])) == max(
        sodium, cid == 517045
    )
    assert 1000 < done["atoms"] < 6000 and min(done["box_nm"]) > 1.8


def test_salt_is_added_as_visible_ions(desk: Simulate) -> None:
    text = study(desk, 517045, {}, salt=0.15)["text"]
    assert "molecule added-sodium: " in text and "molecule chloride: " in text


@pytest.mark.parametrize(
    ("smiles", "name"),
    [
        ("O=C=O", "Carbon dioxide"),
        ("[K+].[Br-]", "Potassium bromide"),
        ("CC(=O)[O-].[NH4+]", "Ammonium acetate"),
    ],
)
def test_other_solutions_get_a_box(desk: Simulate, smiles: str, name: str) -> None:
    source = dict(database="SMILES", smiles=smiles, name=name)
    found = desk.dispatch("simulate-open", dict(source=source), {})
    assert found["ok"], found["record"]["problems"]
    done = desk.dispatch("simulate-study", dict(ticket=found["ticket"], medium=MEDIUM), {})
    assert "\nbox: " in done["text"] and min(done["box_nm"]) >= 2.0
    assert [f for f in done["check"]["findings"] if f["severity"] == "error"] == []


def test_cisplatin_never_becomes_a_study(desk: Simulate) -> None:
    row = RECORDS[5702198]
    source = dict(database="SMILES", smiles=row["SMILES"], name=row["Title"])
    found = desk.dispatch("simulate-open", dict(source=source), {})
    assert not found["ok"] and found["record"]["molecules"] == []
    with pytest.raises(ValueError, match="problems"):
        desk.dispatch("simulate-study", dict(ticket=found["ticket"], medium=MEDIUM), {})
