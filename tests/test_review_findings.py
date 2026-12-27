"""Findings of the independent review of phase 1. Each one fails until it is repaired."""

from __future__ import annotations

import gzip
import json
from dataclasses import replace
from pathlib import Path
from typing import Any

import pytest

from kidepolku import _md
from kidepolku._prepare import PreparationError, Prepared, prepare
from kidepolku._translate import translate
from kidepolku.study import Study

PROTEINS = Path(__file__).parent / "fixtures" / "proteins"
WATER = """study: simulation
molecule water: 216
  model: TIP3P
density: 0.997 g/cm3
cutoff: 0.9 nm
temperature: 300 K
minimize: 0
stage run: 0.04 ps
  ensemble: NVT
engine: OpenMM
"""


def crambin() -> list[str]:
    pytest.importorskip("openmm")
    pytest.importorskip("pdbfixer")
    text = gzip.decompress((PROTEINS / "1CRN.pdb.gz").read_bytes()).decode("ascii")
    return [line for line in text.splitlines() if line.startswith("ATOM")]


def moved(line: str, chain: str) -> str:
    return line[:21] + chain + line[22:30] + f"{float(line[30:38]) + 40:8.3f}" + line[38:]


def told(lines: list[str], *words: str) -> bool:
    """Report whether the file was refused or the record says what happened."""
    try:
        found: Prepared = prepare("\n".join([*lines, "END"]).encode(), "two.pdb")
    except PreparationError:
        return True
    if not found.ok or found.record["atoms"]["kept"] == len(
        [line for line in lines if line.startswith("ATOM")]
    ):
        return True
    rows = json.dumps([found.record["changes"], found.record["problems"]])
    return any(word in rows for word in words)


@pytest.mark.xfail(strict=True, reason="half of the atoms are dropped without a word")
def test_a_second_copy_with_the_same_letter_is_not_dropped_silently() -> None:
    first = crambin()
    assert told([*first, *(moved(line, "A") for line in first)], "twice", "copies")


@pytest.mark.xfail(strict=True, reason="everything after END is dropped without a word")
def test_atoms_after_end_are_not_dropped_silently() -> None:
    first = crambin()
    assert told([*first, "TER", "END", *(moved(line, "B") for line in first)], "END")


@pytest.mark.xfail(strict=True, reason="the broken disulfide is not mentioned")
def test_a_disulfide_that_is_lost_with_a_trimmed_end_is_named() -> None:
    lines = [
        line
        for line in crambin()
        if int(line[22:26]) < 40 or (int(line[22:26]) == 40 and line[12:16] != " O  ")
    ]
    found = prepare("\n".join([*lines, "END"]).encode(), "cut.pdb")
    rows = json.dumps([found.record["changes"], found.record["problems"]])
    assert "CYS A:40 at the end" in rows  # the residue itself is named
    assert "CYS A:3 " in rows  # its partner, which gets a hydrogen, is not


def planted(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, change: Any) -> None:
    pytest.importorskip("openmm")
    setup = Study.parse(WATER).setup()

    def wrong(*args: Any) -> Any:
        made = translate(*args)
        model = json.loads(made.files["model.json"])
        change(model)
        return replace(made, files={**made.files, "model.json": json.dumps(model)})

    monkeypatch.setattr("kidepolku._md.translate", wrong)
    with pytest.raises(ValueError):
        _md.run(setup, "OpenMM", tmp_path, exact=_md.reference(setup))


@pytest.mark.xfail(strict=True, reason="the check does not see fixed distances")
def test_a_wrong_fixed_distance_stops_the_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def change(model: dict[str, Any]) -> None:
        for row in model["molecules"][0]["constraints"][:2]:
            row[2] = 0.105

    planted(tmp_path, monkeypatch, change)


@pytest.mark.xfail(strict=True, reason="the check does not see masses")
def test_a_wrong_mass_stops_the_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def change(model: dict[str, Any]) -> None:
        model["molecules"][0]["sites"][0]["mass"] = 1.0

    planted(tmp_path, monkeypatch, change)


@pytest.mark.xfail(strict=True, reason="one tolerance, made for GROMACS, serves all")
def test_openmm_is_held_to_its_own_precision() -> None:
    """OpenMM meets the reference to 0.04 kJ/mol. An error of 3 kJ/mol must not pass."""
    setup = Study.parse(WATER.replace("216", "4000")).setup()
    exact = dict.fromkeys(("bonds", "angles", "torsions", "lennard-jones"), 0.0)
    exact["coulomb"] = -16_000.0
    found = exact | {"coulomb": -16_003.0}
    checks = _md.compare(setup, found, exact, "OpenMM")
    assert not all(c.ok for c in checks if c.term == "coulomb")
