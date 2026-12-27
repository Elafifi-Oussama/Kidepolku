"""Walk the simulate dialog from a record to a study. No service is contacted."""

import json
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path
from types import SimpleNamespace
from typing import Any
from unittest.mock import patch

import pytest

from kidepolku._prepare import PreparationError, check_record

pytest.importorskip("rdkit")
openff = pytest.importorskip("openff.toolkit", reason="needs OpenFF")

from kidepolku.studio._science import Candidate, _sample_pages  # noqa: E402
from kidepolku.studio._simulate import OPEN, Simulate  # noqa: E402

_DOWNLOAD = "kidepolku.bio._cache._download"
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


@pytest.fixture(autouse=True)
def no_estimates(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("kidepolku.studio._simulate._estimates", lambda setup, names: [])


@dataclass
class Stand:
    """Stand in for LanguageStudies, so these tests need no force field and no engine."""

    files: Path
    texts: list[str] = field(default_factory=list)

    def _read(self, text: str) -> Any:
        self.texts.append(text)
        setup = SimpleNamespace(atoms=2000, box=(2.7, 2.7, 2.7))
        return SimpleNamespace(
            setup=lambda: setup, words={"engine": "all"}, text=lambda: text
        )

    def _check(self, study: Any) -> dict[str, Any]:
        return dict(ticket="t" * 32, text=study.text(), findings=[])


@pytest.fixture
def desk(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Iterator[Simulate]:
    # AM1-BCC takes time and exists on Linux only. The dialog is the same without it.
    monkeypatch.setattr("kidepolku._compound_fields.amber_tools", lambda: False)
    with patch(_DOWNLOAD) as network:
        yield Simulate(Stand(tmp_path / "files"), tmp_path / "cache", True)  # type: ignore[arg-type]
        network.assert_not_called()


def records() -> dict[str, Any]:
    pages = _sample_pages()
    return {str(p.matches[0].cid): Candidate(p, p.matches[0], True) for p in pages}


def opened(desk: Simulate, **source: Any) -> dict[str, Any]:
    return desk.dispatch("simulate-open", dict(source=source), records())


def test_a_sample_goes_from_its_card_to_a_study(desk: Simulate) -> None:
    key = next(iter(records()))
    found = opened(desk, database="PubChem", key=key)
    assert set(found) == {"ticket", "record", "ok", "view"}
    record = found["record"]
    check_record(record)
    assert record["source"]["database"] == "PubChem" and record["source"]["id"] == key
    assert record["source"]["url"].startswith("https://pubchem.ncbi.nlm.nih.gov/")
    assert record["source"]["fetched_at"] and record["source"]["origin"] == "calculated"
    assert found["view"]["format"] == "sdf" and "$$$$" in found["view"]["text"]
    json.dumps(found, allow_nan=False)
    again = desk.dispatch(
        "simulate-review",
        dict(ticket=found["ticket"], choices={"charges": "Gasteiger"}),
        {},
    )
    assert again["ticket"] == found["ticket"] and again["ok"]
    study = desk.dispatch(
        "simulate-study", dict(ticket=found["ticket"], medium=dict(MEDIUM)), {}
    )
    assert set(study) == {"text", "check", "atoms", "box_nm", "estimates"}
    assert study["atoms"] == 2000 and study["box_nm"] == [2.7, 2.7, 2.7]
    assert study["check"]["ticket"] and study["text"].startswith("# ")
    saved = {p.name for p in desk.language.files.iterdir()}
    assert f"{record['name']}.preparation.json" in saved


def test_smiles_with_an_open_centre_is_answered_step_by_step(desk: Simulate) -> None:
    found = opened(desk, database="SMILES", smiles="CC(Cl)Br", name="My compound")
    assert not found["ok"] and found["record"]["name"] == "my-compound"
    with pytest.raises(ValueError, match="problems"):
        desk.dispatch("simulate-study", dict(ticket=found["ticket"], medium=MEDIUM), {})
    choice = next(o for o in found["record"]["options"] if o["setting"] == "stereo")
    picked = desk.dispatch(
        "simulate-review",
        dict(
            ticket=found["ticket"],
            choices=dict(stereo=choice["values"][1][0], charges="Gasteiger"),
        ),
        {},
    )
    assert picked["ok"], picked["record"]["problems"]


def test_the_same_files_are_used_again_and_others_get_a_number(desk: Simulate) -> None:
    def study(**choices: Any) -> str:
        found = opened(desk, database="SMILES", smiles="CC(=O)O", name="acid")
        choices |= {"charges": "Gasteiger"}
        desk.dispatch("simulate-review", dict(ticket=found["ticket"], choices=choices), {})
        medium = dict(MEDIUM)
        return str(
            desk.dispatch(
                "simulate-study", dict(ticket=found["ticket"], medium=medium), {}
            )["text"]
        )

    assert "acid.preparation.json" in study()
    assert "acid.preparation.json" in study()
    assert "acid-2.preparation.json" in study(protonation="pH 7")
    assert "acid-2.preparation.json" in study(protonation="pH 7")
    assert "acid-3.preparation.json" in study(protonation="as given")
    names = sorted(p.name for p in desk.language.files.glob("*.json"))
    assert names == [f"acid{n}.preparation.json" for n in ("-2", "-3", "")]


def test_a_file_of_the_researcher_is_never_replaced(desk: Simulate) -> None:
    desk.language.files.mkdir(parents=True)
    own = desk.language.files / "acid.prepared.sdf"
    own.write_text("mine", encoding="utf-8")
    ticket = opened(desk, database="SMILES", smiles="CC(=O)O", name="acid")["ticket"]
    found = desk.dispatch("simulate-study", dict(ticket=ticket, medium=MEDIUM), {})
    assert "acid-2.preparation.json" in found["text"]
    assert own.read_text(encoding="utf-8") == "mine"


def test_local_files_keep_their_text(desk: Simulate) -> None:
    text = "CC(=O)[O-].[Na+] Sodium acetate\n"
    found = opened(desk, database="local file", name="my salt.smi", text=text)
    assert found["ok"] and found["record"]["source"]["database"] == "local file"
    assert [m["name"] for m in found["record"]["molecules"]] == ["acetate", "sodium"]


def test_offline_sessions_say_what_still_works(desk: Simulate) -> None:
    for source in (
        dict(database="RCSB PDB", id="1UBQ"),
        dict(database="AlphaFold DB", id="P0CG48"),
    ):
        with pytest.raises(ValueError, match="offline") as told:
            opened(desk, **source)
        assert "local file" in str(told.value)


@pytest.mark.parametrize(
    "source",
    [
        {},
        dict(database="PubChem", key="none"),
        dict(database="PubChem", key=["2519"]),
        dict(database="PubChem", key="2519", path="/etc/passwd"),
        dict(database="RCSB PDB", id="../1UBQ"),
        dict(database="AlphaFold DB", id=7),
        dict(database="SMILES", smiles="CCO"),
        dict(database="SMILES", smiles="", name="x"),
        dict(database="SMILES", smiles="CCO\nCCC", name="x"),
        dict(database="local file", name="../x.smi", text="CCO"),
        dict(database="local file", name="x.exe", text="CCO"),
        dict(database="local file", name="x.smi", text=""),
        dict(database="local file", name="x.smi", text="C" * (4 * 1024**2 + 1)),
        dict(database="ChEMBL", id="CHEMBL25"),
    ],
)
def test_bad_sources_are_refused(desk: Simulate, source: dict[str, Any]) -> None:
    with pytest.raises(ValueError):
        opened(desk, **source)


@pytest.mark.parametrize(
    "change",
    [
        dict(water="TIP9P"),
        dict(neutralize="yes"),
        dict(salt=-1),
        dict(salt=float("nan")),
        dict(salt=40),
        dict(padding=0),
        dict(padding=float("inf")),
        dict(padding=200),
        dict(temperature=True),
        dict(time="20"),
        dict(engine="Amber"),
        dict(seed=7),
        dict(cores=0),
    ],
)
def test_bad_surroundings_are_named(desk: Simulate, change: dict[str, Any]) -> None:
    found = opened(desk, database="SMILES", smiles="CCO", name="ethanol")
    with pytest.raises(ValueError, match=next(iter(change))):
        desk.dispatch(
            "simulate-study", dict(ticket=found["ticket"], medium=MEDIUM | change), {}
        )
    assert not desk.language.files.exists()


@pytest.mark.parametrize(
    "choices",
    [
        None,
        ["charges"],
        {"charges": {"a": 1}},
        {"charges": None},
        {"components": [1]},
        {"stereo": "C" * 30000},
        {str(i): "x" for i in range(40)},
    ],
)
def test_bad_choices_are_refused(desk: Simulate, choices: Any) -> None:
    ticket = opened(desk, database="SMILES", smiles="CCO", name="ethanol")["ticket"]
    with pytest.raises(ValueError):
        desk.dispatch("simulate-review", dict(ticket=ticket, choices=choices), {})


def test_a_bad_choice_keeps_the_open_preparation(desk: Simulate) -> None:
    ticket = opened(desk, database="SMILES", smiles="CCO", name="ethanol")["ticket"]
    with pytest.raises(PreparationError, match="charges"):
        desk.dispatch(
            "simulate-review", dict(ticket=ticket, choices={"charges": "none"}), {}
        )
    assert desk.dispatch("simulate-study", dict(ticket=ticket, medium=MEDIUM), {})["text"]


def test_only_the_last_eight_stay_open(desk: Simulate) -> None:
    tickets = [
        opened(desk, database="SMILES", smiles="C" * n, name=f"alkane {n}")["ticket"]
        for n in range(1, OPEN + 2)
    ]
    with pytest.raises(ValueError, match="again"):
        desk.dispatch("simulate-review", dict(ticket=tickets[0], choices={}), {})
    desk.dispatch("simulate-review", dict(ticket=tickets[1], choices={}), {})
    for wrong in (None, 7, "x"):
        with pytest.raises(ValueError, match="again"):
            desk.dispatch("simulate-review", dict(ticket=wrong, choices={}), {})


def test_unknown_requests(desk: Simulate) -> None:
    for action, data in (
        ("simulate-run", {}),
        ("simulate-open", {}),
        ("simulate-open", {"source": "x"}),
        ("simulate-review", {"ticket": "x"}),
        ("simulate-study", {"ticket": "x", "medium": {}, "path": "/"}),
    ):
        with pytest.raises(ValueError):
            desk.dispatch(action, data, {})


def test_crystal_water_needs_the_same_model(desk: Simulate) -> None:
    ticket = opened(desk, database="SMILES", smiles="CCO.O", name="ethanol hydrate")[
        "ticket"
    ]
    choices = dict(components=["ethanol", "crystal-water"], charges="Gasteiger")
    found = desk.dispatch("simulate-review", dict(ticket=ticket, choices=choices), {})
    assert found["ok"], found["record"]["problems"]
    with pytest.raises(ValueError, match="TIP3P"):
        desk.dispatch(
            "simulate-study", dict(ticket=ticket, medium=MEDIUM | {"water": "SPC/E"}), {}
        )


def test_the_session_routes_the_requests_of_the_page(tmp_path: Path) -> None:
    from kidepolku.studio._server import Session

    session = Session(tmp_path / "runs", tmp_path / "cache", True)
    try:
        found = session.dispatch(
            "simulate-open",
            dict(source=dict(database="SMILES", smiles="CC(=O)O.[Pt]", name="refused")),
        )
        assert not found["ok"] and found["view"]["text"].strip()
        with pytest.raises(ValueError, match="problems"):
            session.dispatch(
                "simulate-study", dict(ticket=found["ticket"], medium=dict(MEDIUM))
            )
    finally:
        session.pool.shutdown()
