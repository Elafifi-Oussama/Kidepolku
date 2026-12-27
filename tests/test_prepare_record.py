import copy
from pathlib import Path
from typing import Any

import pytest

from kidepolku._pack import extent, side_for
from kidepolku._prepare import (
    Medium,
    PreparationError,
    Prepared,
    check_record,
    compose,
    prepare,
    record,
)


def made(**changes: Any) -> dict[str, Any]:
    parts: dict[str, Any] = dict(
        name="acetate",
        kind="molecule",
        title="Sodium acetate",
        source=dict(
            database="PubChem",
            id="517045",
            url=None,
            fetched_at=None,
            sha256="0" * 64,
            citation=None,
            origin="given",
        ),
        atoms=dict(deposited=8, total=8),
        changes=[
            dict(what="kept", subject="2 ions", reason="a salt", by="source", setting=None)
        ],
        options=[
            dict(
                setting="charges",
                type="one",
                label="Charges",
                help="",
                values=[["Gasteiger", "Gasteiger"]],
                value="Gasteiger",
            )
        ],
        choices=dict(charges="Gasteiger"),
        problems=[],
        molecules=[
            dict(
                name="acetate",
                count=1,
                lines=[
                    "smiles: CC(=O)[O-]",
                    "forcefield: openff-2.2.1",
                    "charges: Gasteiger",
                ],
                charge=-1,
                atoms=7,
                mass=59.04,
            )
        ],
        extent_nm=0.5,
        files={"acetate.smi": b"CC(=O)[O-]"},
        tools=dict(rdkit="2025.9.6"),
    )
    return record(**(parts | changes))


def test_study_text_shows_every_added_ion() -> None:
    text = compose(made(), Medium(salt=0.15, time=20))
    # (0.5 + 2)^3 nm3 at 0.15 mol/L hold 1.41 pairs. One more sodium balances the acetate.
    assert "molecule acetate: 1\n  smiles: CC(=O)[O-]\n" in text
    assert "molecule sodium: 2\n  model: Na+\n" in text
    assert "molecule chloride: 1\n  model: Cl-\n" in text
    assert "molecule water: fill\n  model: TIP3P\n" in text
    assert "stage run: 20 ps\n  ensemble: NPT\n  pressure: 1 bar\n" in text
    assert "acetate.preparation.json" in text


def test_ions_without_water_are_refused() -> None:
    with pytest.raises(PreparationError, match="Choose a water model"):
        compose(made(), Medium(water=None))
    text = compose(made(), Medium(water=None, neutralize=False))
    assert "ensemble: NPT" not in text and "water" not in text


@pytest.mark.parametrize(
    ("place", "value"),
    [
        (("format",), "other"),
        (("name",), "../x"),
        (("source", "origin"), "real"),
        (("changes", 0, "what"), "improved"),
        (("options", 0, "value"), "AM1-BCC"),
        (("molecules", 0, "count"), 0),
        (("molecules", 0, "name"), "two words"),
    ],
)
def test_contradictory_records_are_refused(place: tuple[Any, ...], value: object) -> None:
    data = copy.deepcopy(made())
    part: Any = data
    for key in place[:-1]:
        part = part[key]
    part[place[-1]] = value
    with pytest.raises(PreparationError):
        check_record(data)


def test_saving_never_replaces_another_file(tmp_path: Path) -> None:
    item = Prepared(made(), {"acetate.smi": b"CC(=O)[O-]"})
    assert item.ok and len(item.save(tmp_path)) == 2
    item.save(tmp_path)  # The same content again is no conflict.
    (tmp_path / "acetate.smi").write_text("CCO")
    with pytest.raises(PreparationError, match="other content"):
        item.save(tmp_path)


def test_an_error_keeps_the_record_but_blocks_the_study() -> None:
    bad = [dict(severity="error", message="Platinum has no parameters.", fix="Use xTB.")]
    item = Prepared(made(problems=bad), {})
    assert not item.ok
    with pytest.raises(PreparationError, match="Solve the problems"):
        compose(made(molecules=[]), Medium())


def test_unknown_files_are_named() -> None:
    with pytest.raises(PreparationError, match="notes.docx"):
        prepare(b"x", "notes.docx")


def test_box_holds_the_turning_molecule() -> None:
    assert extent([(0, 0, 0), (0, 0, 2.0)]) == pytest.approx(2.0)
    assert side_for(2.0, 1.0) == pytest.approx(4.0)


def test_cores_are_written_only_when_there_are_several() -> None:
    assert "cores" not in compose(made(), Medium())
    assert "\ncores: 4\n" in compose(made(), Medium(cores=4))


def test_spc_water_has_no_ions() -> None:
    with pytest.raises(PreparationError, match="not for SPC"):
        compose(made(), Medium(water="SPC"))


def test_a_structure_is_listed_by_its_identifier() -> None:
    source = made()["source"] | dict(database="RCSB PDB", id="1UBQ", origin="experimental")
    found = made(kind="protein", title="STRUCTURE OF UBIQUITIN", source=source)
    assert compose(found, Medium()).startswith("# 1UBQ: STRUCTURE OF UBIQUITIN\n")
    assert compose(made(), Medium()).startswith("# Sodium acetate\n")
