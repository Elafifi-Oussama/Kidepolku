"""Prepare real compounds from recorded PubChem answers. No service is contacted."""

import json
import shutil
from importlib import import_module
from importlib.util import find_spec
from pathlib import Path
from typing import Any

import pytest

from kidepolku._prepare import Medium, PreparationError, Prepared, compose, prepare

Chem: Any = pytest.importorskip("rdkit.Chem")
from kidepolku._prepare_compound import short_name  # noqa: E402

RECORDS = {
    row["CID"]: row
    for row in json.loads(
        (Path(__file__).parent / "fixtures/compounds/pubchem-2026-12-27.json").read_bytes()
    )["PropertyTable"]["Properties"]
}
openff = pytest.mark.skipif(
    find_spec("openff") is None or find_spec("openmm") is None, reason="needs OpenFF"
)
sqm = pytest.mark.skipif(shutil.which("sqm") is None, reason="needs AmberTools")
FAST = {"charges": "Gasteiger"}


def smiles(text: str, title: str = "", **choices: Any) -> Prepared:
    data = f"{text} {title}\n".encode()
    return prepare(data, "x.smi", name=short_name(title or "given", 40), choices=choices)


def pubchem(cid: int, **choices: Any) -> Prepared:
    row = RECORDS[cid]
    return smiles(row["SMILES"], row["Title"], **(FAST | choices))


def errors(found: Prepared) -> str:
    rows = [p for p in found.record["problems"] if p["severity"] == "error"]
    return " ".join(p["message"] + " " + p["fix"] for p in rows)


def warnings(found: Prepared) -> str:
    rows = [p for p in found.record["problems"] if p["severity"] == "warning"]
    return " ".join(p["message"] + " " + p["fix"] for p in rows)


def option(found: Prepared, setting: str) -> dict[str, Any]:
    return next(dict(o) for o in found.record["options"] if o["setting"] == setting)


def lines(found: Prepared) -> dict[str, tuple[int, list[str], int]]:
    return {
        m["name"]: (m["count"], m["lines"], m["charge"]) for m in found.record["molecules"]
    }


@openff
def test_aspirin_becomes_one_molecule_block() -> None:
    found = pubchem(2244)
    assert found.ok, errors(found)
    record = found.record
    assert record["name"] == "aspirin" and record["title"] == "Aspirin"
    assert lines(found) == {
        "aspirin": (
            1,
            [
                "smiles: CC(=O)Oc1ccccc1C(=O)O",
                "forcefield: openff-2.2.1",
                "charges: Gasteiger",
            ],
            0,
        )
    }
    (molecule,) = record["molecules"]
    assert molecule["atoms"] == 21 and molecule["mass"] == pytest.approx(180.16, abs=0.01)
    assert 0.6 < record["extent_nm"] < 1.2
    assert record["source"]["origin"] == "calculated"
    assert set(found.files) == {"aspirin.original.smi", "aspirin.prepared.sdf"}
    # A free carboxylic acid is unusual at pH 7. The warning names the group and the way out.
    assert "carboxylic acid" in warnings(found) and "protonation" in warnings(found)
    text = compose(record, Medium())
    assert "molecule aspirin: 1\n  smiles: CC(=O)Oc1ccccc1C(=O)O\n" in text


@openff
def test_aspirin_at_ph_7_is_an_anion() -> None:
    found = pubchem(2244, protonation="pH 7")
    ((_, rows, charge),) = lines(found).values()
    assert rows[0] == "smiles: CC(=O)Oc1ccccc1C(=O)[O-]" and charge == -1
    moved = next(c for c in found.record["changes"] if "proton" in c["subject"])
    assert moved["what"] == "assigned" and moved["setting"] == "protonation"
    assert moved["by"] == "program" and "2 to 5" in moved["reason"]
    chosen = next(c for c in found.record["changes"] if c["subject"].startswith("pH 7"))
    assert chosen["by"] == "researcher"
    assert "molecule sodium: 1\n  model: Na+" in compose(found.record, Medium())


@openff
def test_sodium_acetate_is_split_into_its_ions() -> None:
    found = pubchem(517045)
    assert found.ok, errors(found)
    assert found.record["name"] == "sodium-acetate"
    rows = lines(found)
    assert rows["sodium"] == (1, ["model: Na+"], 1)
    assert rows["acetate"][1][0] == "smiles: CC(=O)[O-]" and rows["acetate"][2] == -1
    assert {v[0] for v in option(found, "components")["values"]} == {"acetate", "sodium"}
    assert found.record["atoms"] == {"deposited": 8, "total": 8}
    # The researcher can keep the anion alone.
    alone = pubchem(517045, components=["acetate"])
    assert set(lines(alone)) == {"acetate"}
    gone = next(c for c in alone.record["changes"] if c["what"] == "removed")
    assert "sodium" in gone["subject"] and gone["by"] == "researcher"


@openff
def test_ibuprofen_needs_a_choice_of_isomer() -> None:
    found = pubchem(3672)
    assert found.record["name"] == "ibuprofen" and not found.ok
    assert found.record["molecules"] == [] and "stereo" in errors(found)
    choice = option(found, "stereo")
    assert choice["value"] == "" and choice["values"][0][0] == ""
    offered = dict(choice["values"][1:])
    assert len(offered) == 2 and all("[C@" in s for s in offered)
    assert {label.split(":")[0] for label in offered.values()} == {"R", "S"}
    with pytest.raises(PreparationError):
        compose(found.record, Medium())
    s_form = next(k for k, v in offered.items() if v.startswith("S"))
    done = pubchem(3672, stereo=s_form)
    assert done.ok and lines(done)["ibuprofen"][1][0] == f"smiles: {s_form}"
    # The command line can write the label, and the proton does not change the choice.
    assert pubchem(3672, stereo="S").record["molecules"] == done.record["molecules"]
    ion = pubchem(3672, stereo=s_form, protonation="pH 7")
    assert ion.ok and lines(ion)["ibuprofen"][2] == -1
    assert ion.record["choices"]["stereo"] == s_form


def test_an_isomer_of_something_else_is_not_accepted() -> None:
    found = pubchem(3672, stereo="C[C@H](N)C(=O)O")
    assert not found.ok and "C[C@H](N)C(=O)O" in errors(found)
    assert option(found, "stereo")["value"] == ""


@openff
def test_glycine_becomes_a_zwitterion() -> None:
    found = pubchem(750, protonation="pH 7")
    assert found.ok and lines(found)["glycine"][1][0] == "smiles: [NH3+]CC(=O)[O-]"
    assert lines(found)["glycine"][2] == 0
    assert sum("proton" in c["subject"] for c in found.record["changes"]) == 2


def test_cisplatin_stays_whole_and_is_refused() -> None:
    found = pubchem(5702198)
    assert not found.ok and found.record["molecules"] == []
    text = errors(found)
    assert "platinum" in text and "complex" in text
    assert not any(o["setting"] == "components" for o in found.record["options"])
    assert not any(c["what"] == "removed" for c in found.record["changes"])
    # Say only what is true here: the xTB route of Kidepolku knows H, C, N, O and F.
    assert "xtb" in text and "study: optimize" not in text


@pytest.mark.parametrize(
    "text",
    [
        "N.N.[Cl-].[Cl-].[Pt+2]",
        "CC(=O)[O-].CC(=O)[O-].[Ca+2]",
        "[Fe+2].c1cc[cH-]c1.c1cc[cH-]c1",
        "C[Mg]Br",
    ],
)
def test_any_other_metal_stops_the_split(text: str) -> None:
    found = smiles(text, **FAST)
    assert not found.ok and "nothing was taken apart" in errors(found)


def test_a_calcium_salt_names_the_organic_ion_to_use_instead() -> None:
    assert "CC(=O)[O-]" in errors(smiles("CC(=O)[O-].CC(=O)[O-].[Ca+2]"))


def test_a_salt_drawn_with_a_bond_gets_the_right_spelling() -> None:
    assert "CC(=O)[O-].[Na+]" in errors(smiles("CC(=O)O[Na]"))


@openff
@pytest.mark.parametrize(
    ("cid", "atoms", "charge"), [(2519, 24, 0), (54670067, 20, 0), (60823, 76, 0)]
)
def test_other_live_records(cid: int, atoms: int, charge: int) -> None:
    found = pubchem(cid)
    assert found.ok, errors(found)
    (molecule,) = found.record["molecules"]
    assert molecule["atoms"] == atoms and molecule["charge"] == charge


@openff
def test_given_stereo_is_kept_and_listed() -> None:
    found = pubchem(60823, protonation="pH 7")
    row = next(c for c in found.record["changes"] if "stereo" in c["subject"])
    assert row["what"] == "kept" and row["by"] == "source" and "R,R" in row["subject"]


@openff
@pytest.mark.parametrize("cid", [2244, 2519, 750, 54670067, 60823])
@pytest.mark.parametrize("protonation", ["as given", "pH 7"])
def test_the_prepared_molecule_has_the_published_key(cid: int, protonation: str) -> None:
    """PubChem made these keys. Only the last letter of a key depends on the protons."""
    found = pubchem(cid, protonation=protonation)
    written = found.record["molecules"][0]["lines"][0].removeprefix("smiles: ")
    key, given = Chem.MolToInchiKey(Chem.MolFromSmiles(written)), RECORDS[cid]["InChIKey"]
    assert key[:-1] == given[:-1]
    assert protonation == "pH 7" or key == given
    # The file with coordinates holds the same molecule as the study.
    sdf = found.files[f"{found.record['name']}.prepared.sdf"].decode()
    assert Chem.MolToInchiKey(Chem.MolFromMolBlock(sdf)) == key


@openff
def test_s_ibuprofen_is_dexibuprofen() -> None:
    found = pubchem(3672, stereo="S")
    written = found.record["molecules"][0]["lines"][0].removeprefix("smiles: ")
    key = Chem.MolToInchiKey(Chem.MolFromSmiles(written))
    assert key == "HEFNNWSXXWATRW-JTQLQIEISA-N"


@openff
def test_hydrate_water_is_removed_and_can_be_kept() -> None:
    found = smiles("Cn1c(=O)c2c(ncn2C)n(C)c1=O.O", "Caffeine monohydrate", **FAST)
    assert set(lines(found)) == {"caffeine"}
    gone = next(c for c in found.record["changes"] if c["what"] == "removed")
    assert "1 water" in gone["subject"] and gone["setting"] == "components"
    kept = smiles(
        "Cn1c(=O)c2c(ncn2C)n(C)c1=O.O",
        "Caffeine monohydrate",
        components=["caffeine", "crystal-water"],
        **FAST,
    )
    assert lines(kept)["crystal-water"] == (1, ["model: TIP3P"], 0)


@openff
def test_a_hydrochloride_written_as_neutral_parts() -> None:
    metformin = "CN(C)C(=N)N=C(N)N.Cl"  # PubChem CID 14219
    found = smiles(metformin, "Metformin hydrochloride", **FAST)
    assert found.ok, errors(found)
    assert option(found, "protonation")["value"] == "pH 7"
    rows = lines(found)
    assert rows["metformin"][1][0] == "smiles: CN(C)C(=[NH2+])N=C(N)N"
    assert rows["metformin"][2] == 1 and rows["chloride"] == (1, ["model: Cl-"], -1)
    why = next(c for c in found.record["changes"] if c["subject"].startswith("pH 7"))
    assert why["by"] == "program" and "hydrogen chloride" in why["reason"]
    # The form as written has a molecule of HCl beside a base. That is not a salt.
    neutral = smiles(metformin, "Metformin hydrochloride", protonation="as given", **FAST)
    assert not neutral.ok and "hydrogen chloride" in errors(neutral)


@openff
def test_equal_parts_are_counted_and_reduced() -> None:
    found = smiles("CC(=O)[O-].[K+].CC(=O)[O-].[K+]", "Potassium acetate", **FAST)
    assert {k: v[0] for k, v in lines(found).items()} == {"acetate": 1, "potassium": 1}
    assert any("2 : 2" in c["reason"] for c in found.record["changes"])
    phthalate = smiles(
        "[O-]C(=O)c1ccccc1C(=O)[O-].[Na+].[Na+]", "Disodium phthalate", **FAST
    )
    assert {k: v[0] for k, v in lines(phthalate).items()} == {"phthalate": 1, "sodium": 2}


@openff
def test_two_larger_parts_go_together_or_one_by_one() -> None:
    text = "Cn1c(=O)c2c(ncn2C)n(C)c1=O.OC(=O)CC(O)(CC(=O)O)C(=O)O"
    both = smiles(text, "Caffeine citrate", **FAST)
    assert both.ok and list(lines(both)) == ["caffeine", "C6H8O7"]
    assert "solution" in warnings(both) and "components" in warnings(both)
    one = smiles(text, "Caffeine citrate", components=["caffeine"], **FAST)
    assert one.ok and list(lines(one)) == ["caffeine"]
    other = smiles(text, "Caffeine citrate", components=["C6H8O7"], **FAST)
    # Side by side they need the sum of both widths.
    widths = one.record["extent_nm"] + other.record["extent_nm"]
    assert both.record["extent_nm"] == pytest.approx(widths)


@openff
def test_an_ionic_liquid_gets_the_way_to_the_pure_liquid() -> None:
    found = smiles(
        "CCCCn1cc[n+](C)c1.O=S(=O)([N-]S(=O)(=O)C(F)(F)F)C(F)(F)F", "[BMIM][TFSI]", **FAST
    )
    assert found.ok and sum(m["charge"] for m in found.record["molecules"]) == 0
    assert "density" in warnings(found) and "language editor" in warnings(found)


@openff
def test_an_atom_without_gasteiger_charge_is_explained() -> None:
    text = errors(smiles("F[P-](F)(F)(F)(F)F", "Hexafluorophosphate", **FAST))
    assert "six bonds" in text and "NaN" not in text


def test_a_free_proton_is_named() -> None:
    text = errors(smiles("CC(=O)[O-].[H+]", "Acetic acid", **FAST))
    assert "free proton" in text and "CC(=O)O" in text


@openff
def test_xenon_has_a_parameter_of_its_own_and_argon_has_none() -> None:
    assert smiles("[Xe]", "Xenon", **FAST).ok
    argon = smiles("[Ar]", "Argon", **FAST)
    assert not argon.ok and "argon (Ar)" in errors(argon)


@openff
def test_ions_alone_are_a_solution_too() -> None:
    found = smiles("[Na+].[Cl-]", "Sodium chloride")
    assert found.ok and set(lines(found)) == {"sodium", "chloride"}
    assert found.record["extent_nm"] == 0


def test_water_itself_is_explained() -> None:
    assert "model: TIP3P" in errors(smiles("O", "Water"))


@pytest.mark.parametrize(
    ("text", "words"),
    [
        ("CC1(C)CCCC(C)(C)N1[O]", ["unpaired electron", "multiplicity"]),
        ("[2H]C([2H])([2H])O", ["isotope", "natural_masses"]),
        ("*CC*", ["polymer", "end groups"]),
        ("OB(O)c1ccccc1", ["boron", "study: optimize"]),
        ("C[Si](C)(C)C", ["silicon", "study: optimize"]),
    ],
)
@openff
def test_clear_answers_for_what_the_force_field_cannot_do(
    text: str, words: list[str]
) -> None:
    found = smiles(text, "test compound", **FAST)
    assert not found.ok and found.record["molecules"] == []
    assert all(word in errors(found) for word in words), errors(found)


@openff
def test_the_advice_for_boron_is_a_study_that_works() -> None:
    from kidepolku.study import Study

    fix = next(
        p["fix"]
        for p in smiles("OB(O)c1ccccc1", **FAST).record["problems"]
        if p["severity"] == "error"
    )
    words = dict(
        part.split(": ", 1) for part in fix.split("write ", 1)[1].rstrip(".").split(" / ")
    )
    assert Study(**words).check().ok


@openff
def test_natural_masses_instead_of_isotopes() -> None:
    found = smiles("[2H]C([2H])([2H])O", "Methanol-d3", natural_masses=True, **FAST)
    assert found.ok and found.record["molecules"][0]["mass"] == pytest.approx(
        32.04, abs=0.01
    )
    assert any("isotope" in c["subject"] for c in found.record["changes"])


@openff
def test_a_missing_parameter_names_its_atoms() -> None:
    text = errors(smiles("FS(F)(F)(F)(F)F", "Sulfur hexafluoride", **FAST))
    assert "F, S, F" in text and "angle" in text


@openff
def test_same_input_and_choices_give_the_same_record() -> None:
    a, b = pubchem(750, protonation="pH 7"), pubchem(750, protonation="pH 7")
    assert a.record == b.record and a.files == b.files


@pytest.mark.parametrize(
    "choices",
    [
        {"charges": "RESP"},
        {"forcefield": "gaff"},
        {"protonation": "pH 9"},
        {"components": ["gold"]},
        {"colour": "red"},
        {"natural_masses": "yes"},
    ],
)
def test_unknown_choices_are_named(choices: dict[str, Any]) -> None:
    with pytest.raises(PreparationError, match=next(iter(choices))):
        heavy = "natural_masses" in choices
        smiles(("[2H]" if heavy else "") + "CC(=O)[O-].[Na+]", "", **choices)


@openff
def test_a_choice_without_effect_is_said() -> None:
    assert "stereo" in warnings(smiles("CCO", "Ethanol", stereo="R", **FAST))


@pytest.mark.parametrize(
    ("data", "words"),
    [
        (b"", "empty"),
        (b"C1CC\n", "SMILES"),
        (b"CN(C)(C)(C)C\n", "valence"),
        (b"CCO ethanol\nCCC propane\n", "2 molecules"),
        (b"CC |$R1$|\n", "extension"),
        (b"\xff\xfe\x00", "text"),
    ],
)
def test_files_that_are_no_molecule(data: bytes, words: str) -> None:
    with pytest.raises(PreparationError, match=words):
        prepare(data, "x.smi")


@pytest.mark.parametrize(
    ("title", "name"),
    [
        ("Ibuprofen, (+-)-", "ibuprofen"),
        ("Sodium Acetate", "sodium-acetate"),
        ("L-Ascorbic Acid", "L-ascorbic-acid"),
        ("(2S)-2-aminopropanoic acid", "aminopropanoic-acid"),
        ("1,3,7-trimethylpurine-2,6-dione", "trimethylpurine-2-6"),
        ("azane;dichloroplatinum", "azane"),
        ("أسبرين", "molecule"),
        ("4-", "molecule"),
        ("N,N-Dimethylformamide", "N-N-dimethylformamid"),
        ("β-Alanine", "alanine"),
    ],
)
def test_names_that_a_study_accepts(title: str, name: str) -> None:
    assert short_name(title) == name


def test_file_names_can_be_longer_than_block_names() -> None:
    assert short_name("Sodium Dodecyl Sulfate", 40) == "sodium-dodecyl-sulfate"


def embedded(text: str, title: str, *, hydrogens: bool = True) -> bytes:
    embed: Any = pytest.importorskip("rdkit.Chem.rdDistGeom")
    mol = Chem.AddHs(Chem.MolFromSmiles(text))
    assert embed.EmbedMolecule(mol, randomSeed=11) == 0
    mol = mol if hydrogens else Chem.RemoveHs(mol)
    mol.SetProp("_Name", title)
    return (str(Chem.MolToMolBlock(mol)) + "$$$$\n").encode()


@openff
def test_given_coordinates_are_used() -> None:
    data = embedded("C[C@H](N)C(=O)O", "L-Alanine")
    found = prepare(data, "alanine.sdf", choices=FAST)
    assert found.ok, errors(found)
    rows = lines(found)["L-alanine"][1]
    assert rows[0] == "file: alanine.prepared.sdf"
    assert set(found.files) == {"alanine.original.sdf", "alanine.prepared.sdf"}
    assert found.files["alanine.original.sdf"] == data
    assert found.record["source"]["origin"] == "given"
    given = Chem.MolFromMolBlock(data.decode(), removeHs=False)
    kept = Chem.MolFromMolBlock(
        found.files["alanine.prepared.sdf"].decode(), removeHs=False
    )
    moved = given.GetConformer().GetPositions() - kept.GetConformer().GetPositions()
    assert abs(moved).max() < 1e-4


@openff
def test_missing_hydrogens_are_added_to_given_coordinates() -> None:
    data = embedded("C[C@H](N)C(=O)O", "L-Alanine", hydrogens=False)
    found = prepare(data, "alanine.sdf", choices=FAST | {"protonation": "pH 7"})
    assert found.ok, errors(found)
    added = next(c for c in found.record["changes"] if c["what"] == "added")
    assert "7 hydrogen atoms" in added["subject"]
    assert found.record["molecules"][0]["atoms"] == 13
    kept = Chem.MolFromMolBlock(
        found.files["alanine.prepared.sdf"].decode(), removeHs=False
    )
    assert Chem.MolToSmiles(Chem.RemoveHs(kept)) == Chem.CanonSmiles(
        "C[C@H]([NH3+])C(=O)[O-]"
    )


def test_a_flat_drawing_is_read_as_a_formula() -> None:
    depict: Any = pytest.importorskip("rdkit.Chem.rdDepictor")
    mol = Chem.MolFromSmiles("C[C@H](N)C(=O)O")
    depict.Compute2DCoords(mol)
    found = prepare(Chem.MolToMolBlock(mol).encode(), "drawing.mol", choices=FAST)
    assert found.record["source"]["origin"] == "calculated"
    if found.record["molecules"]:
        assert found.record["molecules"][0]["lines"][0].startswith("smiles: C[C@H](N)")


@openff
def test_a_flat_molecule_keeps_its_coordinates() -> None:
    # Benzene lies in one plane. Its file says 3D in the second line.
    text = embedded("c1ccccc1", "Benzene").decode()
    flat = Chem.MolFromMolBlock(text, removeHs=False)
    place = flat.GetConformer()
    points = place.GetPositions()
    middle = points - points.mean(axis=0)
    axes = import_module("numpy").linalg.svd(middle)[2]
    for i, (x, y, _) in enumerate(middle @ axes.T):
        place.SetAtomPosition(i, (x, y, 0.0))
    data = (str(Chem.MolToMolBlock(flat)) + "$$$$\n").encode()
    found = prepare(data, "benzene.sdf", choices=FAST)
    assert found.ok and found.record["molecules"][0]["lines"][0].startswith("file: ")


def test_coordinates_in_another_unit_are_noticed() -> None:
    mol = Chem.MolFromMolBlock(embedded("CCO", "Ethanol").decode(), removeHs=False)
    place = mol.GetConformer()
    for i, point in enumerate(place.GetPositions() / 10):
        place.SetAtomPosition(i, point)
    with pytest.raises(PreparationError, match="angstrom"):
        prepare(Chem.MolToMolBlock(mol).encode(), "nm.sdf")


def test_a_metal_atom_is_no_ion() -> None:
    text = errors(smiles("[Na]", "Sodium"))
    assert "[Na+]" in text and "bond" not in text


@openff
def test_the_file_decides_what_smiles_cannot_say() -> None:
    assert "stereo axis" in warnings(smiles("CC=C=CC", "Penta-2,3-diene", **FAST))
    solid = prepare(embedded("CC=C=CC", "Penta-2,3-diene"), "diene.sdf", choices=FAST)
    assert "stereo axis" not in warnings(solid)


def test_several_records_in_one_file_are_refused() -> None:
    data = embedded("CCO", "a") + embedded("CCC", "b")
    with pytest.raises(PreparationError, match="2 molecules"):
        prepare(data, "many.sdf")


@openff
@sqm
def test_am1_bcc_is_the_default_when_it_can_run() -> None:
    found = smiles("CC(=O)[O-]", "Acetate")
    assert found.ok and option(found, "charges")["value"] == "AM1-BCC"
    assert lines(found)["acetate"][1][2] == "charges: AM1-BCC"


@openff
@sqm
def test_a_proton_that_moves_during_am1_bcc_is_found() -> None:
    # sqm relaxes the molecule in vacuum. In beta-alanine one proton goes from N to O, and
    # the charges then belong to another molecule. In glycine it stays.
    good = smiles("[NH3+]CC(=O)[O-]", "Glycine")
    assert good.ok and option(good, "charges")["value"] == "AM1-BCC"
    beta = smiles("[NH3+]CCC(=O)[O-]", "beta-Alanine")
    assert beta.ok and option(beta, "charges")["value"] == "Gasteiger"
    why = next(c for c in beta.record["changes"] if "charges" in c["subject"])
    assert "proton" in why["reason"] and why["by"] == "program"
    forced = smiles("[NH3+]CCC(=O)[O-]", "beta-Alanine", charges="AM1-BCC")
    assert not forced.ok and "proton" in errors(forced)


@openff
@sqm
def test_the_cost_of_am1_bcc_is_said_and_not_paid_during_the_review() -> None:
    import time

    row = RECORDS[60823]
    start = time.monotonic()
    found = smiles(row["SMILES"], row["Title"])
    assert time.monotonic() - start < 60
    assert found.ok and option(found, "charges")["value"] == "AM1-BCC"
    assert "76 atoms" in warnings(found) and "minutes" in warnings(found)


def test_another_likely_tautomer_is_a_warning_only() -> None:
    found = smiles("Oc1ccccn1", "2-hydroxypyridine", **FAST)
    assert "O=c1cccc[nH]1" in warnings(found)
    if found.record["molecules"]:
        assert found.record["molecules"][0]["lines"][0] == "smiles: Oc1ccccn1"
    assert "tautomer" not in warnings(pubchem(54670067))  # ascorbic acid


def test_a_very_large_molecule_is_described_not_forbidden(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import kidepolku._prepare_compound as module

    # RDKit needs a minute for the shape of 160 atoms in a chain, so lower the mark instead.
    monkeypatch.setattr(module, "LARGE", 10)
    found = smiles("C" * 16, "Hexadecane", **FAST)
    assert "16 heavy atoms" in warnings(found) and "heavy" not in errors(found)


def test_missing_rdkit_says_how_to_install_it(monkeypatch: pytest.MonkeyPatch) -> None:
    import kidepolku._prepare_compound as module

    def absent() -> Any:
        raise RuntimeError("missing")

    monkeypatch.setattr(module, "chemistry", absent)
    with pytest.raises(PreparationError, match=r"pip install 'kidepolku\[rdkit\]'"):
        prepare(b"CCO\n", "x.smi")
