"""Offer real stereoisomers and settle the ones that exist only on paper."""

from typing import Any

import pytest

from kidepolku._isomers import MOST, isomers, settle, unwritten

Chem: Any = pytest.importorskip("rdkit.Chem")


def full(smiles: str) -> Any:
    return Chem.AddHs(Chem.MolFromSmiles(smiles))


@pytest.mark.parametrize(
    ("smiles", "labels"),
    [
        ("CC(C)CC1=CC=C(C=C1)C(C)C(=O)O", {"R", "S"}),  # ibuprofen
        ("OC(C(O)C(=O)O)C(=O)O", {"R,R", "S,S", "R,S"}),  # tartaric acid with its meso form
        ("CC=CC", {"E", "Z"}),
        ("CC=NO", {"E", "Z"}),
        ("CC1CCC(C)CC1", {"r,r", "s,s"}),  # cis and trans
        ("CS(=O)CC", {"R", "S"}),  # a sulfoxide does not invert
        ("COP(=S)([O-])OCC", {"R", "S"}),  # neither does a phosphorothioate
    ],
)
def test_real_isomers(smiles: str, labels: set[str]) -> None:
    found = isomers(full(smiles))
    assert {",".join(sorted(row.label.split(","))) for row in found} == labels
    assert len({row.smiles for row in found}) == len(labels)


@pytest.mark.parametrize(
    "smiles",
    [
        "CCO",
        "CC(C)Cc1ccc(cc1)[C@@H](C)C(=O)O",
        "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
        "CN(CC)CCC",  # an amine turns over at once
        "CP(=O)(O)OCC",  # the proton hops between two equal oxygens
        "OP(=O)([O-])OC",
        "CC(=N)N",  # the N-H of an amidine
        "CN(C)C(=N)N=C(N)N",
        "C[NH+](CC)CCC",  # water exchanges this proton
        "C[NH+]=C(N)NCC",
    ],
)
def test_no_question_without_a_real_isomer(smiles: str) -> None:
    assert isomers(full(smiles)) == []


@pytest.mark.parametrize(
    ("smiles", "words"),
    [
        ("CP(=O)(O)OCC", "P"),
        ("CN(C)C(=N)N=C(N)N", "N"),
        ("C[NH+](CC)CCC", "N"),
        ("C[NH+]=C(N)NCC", "N"),
    ],
)
def test_paper_isomers_are_settled_and_named(smiles: str, words: str) -> None:
    mol, notes = settle(full(smiles))
    assert len(notes) == 1 and words in notes[0].subject and notes[0].reason
    left = [x for x in Chem.FindPotentialStereo(mol) if str(x.specified) == "Unspecified"]
    assert left == []
    # The same input gives the same choice.
    again, _ = settle(full(smiles))
    assert Chem.MolToSmiles(mol) == Chem.MolToSmiles(again)


def test_given_stereo_survives() -> None:
    drug = (
        "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O"
    )
    mol, notes = settle(full(drug))
    assert notes == [] and isomers(mol) == []
    assert Chem.MolToSmiles(Chem.RemoveHs(mol)) == str(Chem.CanonSmiles(drug))


def test_a_small_bridge_has_no_impossible_isomer() -> None:
    found = isomers(full("O=C1CC2CCC1C2"))  # norcamphor, two centres but one pair
    assert {row.label for row in found} == {"R,S", "S,R"}


@pytest.mark.parametrize("smiles", ["CN1C2CCC1CC(C2)O", "C[NH+]1C2CCC1CC(C2)O"])
def test_tropine_has_two_forms_with_and_without_its_proton(smiles: str) -> None:
    found = isomers(full(smiles))
    assert len(found) == 2
    assert not any("[N@" in row.smiles for row in found)


def test_strained_but_real_rings_stay_in_the_list() -> None:
    # Trans-cyclooctene can be bought.
    assert {row.label for row in isomers(full("C1=CCCCCCC1"))} == {"E", "Z"}


def test_more_isomers_than_a_person_can_review() -> None:
    glucose = "OCC1OC(O)C(O)C(O)C1O"
    assert len(isomers(full(glucose))) > MOST


def test_stereo_that_smiles_cannot_write_is_reported() -> None:
    assert unwritten(full("CC=C=CC")) and not unwritten(full("CC(=O)O"))
