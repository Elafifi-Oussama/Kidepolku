"""The recorded answers of the simulate page keep the shape that the server promises.

They hold real facts: PDBFixer counts for 1UBQ and 1BHL, RDKit structures for the compounds,
and one real run of ubiquitin (vacuum, 5 ps, three engines). Estimated times are made up.
"""

import json
from pathlib import Path
from typing import Any

import pytest

from kidepolku._prepare import Medium, check_record, compose

FOLDER = Path(__file__).parent / "fixtures" / "simulate"
CASES = sorted(p for p in FOLDER.glob("*.json") if p.name != "result.json")


def _read(path: Path) -> dict[str, Any]:
    data: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    return data


@pytest.mark.parametrize("path", CASES, ids=lambda p: p.stem)
def test_recorded_answers_have_the_shape_of_the_contract(path: Path) -> None:
    case = _read(path)
    for answer in (case["open"], *(r["answer"] for r in case["reviews"])):
        assert set(answer) == {"ticket", "record", "ok", "view"}
        record = answer["record"]
        check_record(record)
        errors = [p for p in record["problems"] if p["severity"] == "error"]
        assert answer["ok"] == (bool(record["molecules"]) and not errors)
        # A refusal always says what the researcher can do instead.
        assert all(p["fix"] for p in record["problems"])
        settings = {o["setting"] for o in record["options"]}
        assert {c["setting"] for c in record["changes"]} <= settings | {None}
        assert answer["view"]["format"] in ("pdb", "sdf")
    if study := case["study"]:
        assert set(study) == {"text", "check", "atoms", "box_nm", "estimates"}
        assert study["check"]["text"] == study["text"]
        ready = [case["open"], *(r["answer"] for r in case["reviews"])]
        texts = [compose(a["record"], Medium()) for a in ready if a["ok"]]
        assert study["text"] in texts


def test_there_is_a_refusal_a_choice_and_a_protein() -> None:
    names = {p.stem for p in CASES}
    assert {"1ubq", "1bhl-gap", "aspirin", "sodium-acetate", "cisplatin"} <= names
    assert not _read(FOLDER / "cisplatin.json")["open"]["ok"]
    result = _read(FOLDER / "result.json")
    assert set(result["solutes"]) == {"LAMMPS", "OpenMM", "GROMACS"}
    assert result["start"]["text"].startswith("ATOM")
