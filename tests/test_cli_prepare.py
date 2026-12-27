"""Prepare a record from the command line. No service is contacted."""

import json
import sys
from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest

from kidepolku._prepare import PreparationError
from kidepolku._records import describe, read_choices
from kidepolku.cli import main

pytest.importorskip("rdkit")
_DOWNLOAD = "kidepolku.bio._cache._download"
LIVE = Path(__file__).parent / "fixtures/compounds/pubchem-2026-12-27.json"


def openff() -> None:
    pytest.importorskip("openff.toolkit", reason="needs OpenFF")


@pytest.fixture(autouse=True)
def quick(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.setattr("kidepolku._compound_fields.shutil.which", lambda name: None)
    monkeypatch.chdir(tmp_path)


def run(*words: str) -> int:
    with patch.object(sys, "argv", ["kidepolku", "prepare", *words]):
        return main()


def test_a_smiles_becomes_files_and_a_study(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    openff()
    words = ("--smiles", "CC(=O)[O-].[Na+]", "--name", "Sodium acetate", "--study")
    assert run(*words, "--salt", "0.15", "--padding", "1.2", "--time", "50") == 0
    shown = capsys.readouterr().out
    assert "1 × acetate, 7 atoms, -1 e" in shown and "model: Na+" in shown
    assert "charges = Gasteiger" in shown and "kidepolku run sodium-acetate.study" in shown
    text = (tmp_path / "sodium-acetate.study").read_text(encoding="utf-8")
    assert "padding: 1.2 nm" in text and "stage run: 50 ps" in text
    assert "molecule water: fill\n  model: TIP3P" in text
    record = json.loads((tmp_path / "sodium-acetate.preparation.json").read_bytes())
    assert record["source"]["database"] == "SMILES"
    # Running it again changes nothing. Other settings never replace the study.
    assert run(*words, "--salt", "0.15", "--padding", "1.2", "--time", "50") == 0
    assert run(*words) == 2 and "--name" in capsys.readouterr().err
    assert (tmp_path / "sodium-acetate.study").read_text(encoding="utf-8") == text


def test_an_open_question_writes_nothing_and_shows_the_way(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    assert run("--smiles", "CC(C)Cc1ccc(cc1)C(C)C(=O)O", "--name", "ibuprofen") == 1
    shown = capsys.readouterr().out
    assert "ERROR" in shown and "--set stereo=" in shown and "[C@@H]" in shown
    assert list(tmp_path.iterdir()) == []


def test_choices_are_read_as_their_type(tmp_path: Path) -> None:
    openff()
    words = ("--smiles", "CC(C)Cc1ccc(cc1)C(C)C(=O)O", "--name", "ibuprofen")
    assert (
        run(*words, "--set", "stereo=S", "--set", "protonation=pH 7", "--water", "none")
        == 0
    )
    record = json.loads((tmp_path / "ibuprofen.preparation.json").read_bytes())
    assert record["molecules"][0]["charge"] == -1
    assert any(c["by"] == "researcher" for c in record["changes"])


def test_a_file_and_an_output_folder(tmp_path: Path) -> None:
    openff()
    (tmp_path / "eth.smi").write_text("CCO ethanol\n", encoding="utf-8")
    assert run("eth.smi", "--output", "out", "--study") == 0
    assert {p.name for p in (tmp_path / "out").iterdir()} == {
        "eth.original.smi",
        "eth.prepared.sdf",
        "eth.preparation.json",
        "eth.study",
    }


def test_a_pubchem_number(tmp_path: Path) -> None:
    openff()
    row = json.loads(LIVE.read_bytes())["PropertyTable"]["Properties"][0]
    answer = json.dumps({"PropertyTable": {"Properties": [row]}}).encode(), None
    with patch(_DOWNLOAD, side_effect=[answer]) as network:
        assert run("2244", "--cid", "--cache-dir", "cache") == 0
        assert run("--cid", "2244", "--cache-dir", "cache", "--offline") == 0
        assert network.call_count == 1
    record = json.loads((tmp_path / "aspirin.preparation.json").read_bytes())
    assert record["source"]["id"] == "2244" and record["title"] == "Aspirin"


@pytest.mark.parametrize(
    ("words", "says"),
    [
        (("missing.smi",), "missing.smi"),
        (("--cid", "aspirin"), "CID"),
        (("--pdb", "../x"), "PDB"),
        (("--pdb", "1UBQ", "--offline", "--cache-dir", "none"), "offline"),
        (("--smiles", "C1CC"), "SMILES"),
        (("--smiles", "CCO", "--set", "charges"), "setting=value"),
        (("--smiles", "CCO", "--set", "ph=7"), "ph"),
        (("--smiles", "CCO", "--set", "charges=RESP"), "RESP"),
        (("--smiles", "CCO", "--water", "TIP9P"), "water"),
        (("--smiles", "CCO", "--padding", "0"), "padding"),
    ],
)
def test_mistakes_are_explained(
    words: tuple[str, ...], says: str, capsys: pytest.CaptureFixture[str], tmp_path: Path
) -> None:
    assert run(*words) == 2
    told = capsys.readouterr().err
    assert says in told and "Traceback" not in told
    assert not list(tmp_path.glob("*.json"))


def test_every_type_of_option_can_be_written() -> None:
    def option(setting: str, kind: str, values: list[Any], value: Any) -> dict[str, Any]:
        return dict(
            setting=setting, type=kind, label="", help="", values=values, value=value
        )

    record = dict(
        options=[
            option("chains", "many", [["A", "A"], ["B", "B"]], ["A"]),
            option("ph", "number", [0, 14, 0.1], 7.0),
            option("rebuild_missing", "yes", [], True),
            option("altloc", "one", [["A", "A"]], "A"),
        ]
    )
    items = ["chains=A, B", "ph=6.5", "rebuild_missing=no", "altloc=A"]
    assert read_choices(record, items) == dict(
        chains=["A", "B"], ph=6.5, rebuild_missing=False, altloc="A"
    )
    for wrong in ("ph=acid", "rebuild_missing=maybe", "colour=red", "ph"):
        with pytest.raises(PreparationError):
            read_choices(record, [wrong])


def test_a_protein_record_can_be_shown() -> None:
    record = dict(
        name="1UBQ",
        kind="protein",
        title="Ubiquitin",
        source=dict(database="RCSB PDB", id="1UBQ", origin="experimental"),
        atoms=dict(deposited=660, total=1231),
        extent_nm=5.0,
        molecules=[
            dict(
                name="protein",
                count=1,
                atoms=1231,
                charge=0,
                mass=8564.7,
                lines=["file: x"],
            )
        ],
        changes=[
            dict(
                what="removed", subject="58 waters", reason="r", by="program", setting="ph"
            )
        ],
        options=[
            dict(setting="ph", type="number", label="", values=[0, 14, 0.1], value=7.0),
            dict(
                setting="chains",
                type="many",
                label="",
                values=[["A", "76 residues"]],
                value=[],
            ),
            dict(setting="rebuild", type="yes", label="", values=[], value=True),
        ],
        problems=[dict(severity="warning", message="m", fix="f")],
    )
    text = describe(record)
    assert "experimental coordinates" in text and "a number from 0 to 14" in text
    assert "(nothing chosen)" in text and "rebuild = yes" in text and "WARNING  m" in text
