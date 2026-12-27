"""Preparation of deposited proteins, checked against the files and OpenMM itself."""

import gzip
import io
import math
import sys
from collections.abc import Callable
from functools import cache
from pathlib import Path
from typing import Any

import pytest

from kidepolku._prepare import PreparationError, Prepared, check_record, prepare

mm = pytest.importorskip("openmm")
app = pytest.importorskip("openmm.app")
pytest.importorskip("pdbfixer")
np = pytest.importorskip("numpy")

from kidepolku._amber import parameters  # noqa: E402

unit = mm.unit
PROTEINS = Path(__file__).parent / "fixtures" / "proteins"
MSE = {"replace_modified": True}


def deposited(name: str) -> bytes:
    return gzip.decompress((PROTEINS / f"{name}.pdb.gz").read_bytes())


@cache
def _made(name: str, modified: bool) -> Prepared:
    return prepare(deposited(name), f"{name}.pdb", choices=MSE if modified else None)


def made(name: str) -> Prepared:
    return _made(name, name == "1A8O")


def pdb_of(item: Prepared) -> bytes:
    return item.files[f"{item.record['name']}.prepared.pdb"]


def rows(data: bytes) -> dict[tuple[str, str], tuple[float, ...]]:
    """List heavy ATOM rows by residue and name, straight from the columns."""
    found = {}
    for line in data.decode("ascii").splitlines():
        if line.startswith("ENDMDL"):
            break
        if line.startswith("ATOM") and line[76:78].strip() not in ("H", "D"):
            place = tuple(float(line[i : i + 8]) for i in (30, 38, 46))
            found[line[21:27].strip(), line[12:16].strip()] = place
    return found


def subjects(item: Prepared, what: str) -> str:
    rows = (c for c in item.record["changes"] if c["what"] == what)
    return "\n".join(f"{c['subject']} | {c['reason']}" for c in rows)


def problems(item: Prepared, severity: str) -> str:
    return "\n".join(
        f"{p['message']} {p['fix']}"
        for p in item.record["problems"]
        if p["severity"] == severity
    )


def edited(name: str, change: Callable[[str], str | None]) -> bytes:
    """Change or drop single rows of a deposited file."""
    lines = deposited(name).decode("ascii").splitlines()
    return "\n".join(x for x in map(change, lines) if x is not None).encode()


# Net charges follow from the sequences at pH 7, with both ends charged:
# 1UBQ 11 K/R + 1 - 11 D/E - 1, 1CRN 2 + 1 - 2 - 1, and so on.
@pytest.mark.parametrize(
    ("name", "atoms", "charge", "bridges", "chains"),
    [
        ("1UBQ", 1231, 0, 0, 1),
        ("1CRN", 642, 0, 3, 1),
        ("1VII", 596, 2, 0, 1),
        ("3SGB", None, None, 5, 2),
        ("1HPX", None, None, 0, 2),
        ("1A8O", None, None, 1, 1),
    ],
)
def test_real_proteins(
    name: str, atoms: int | None, charge: int | None, bridges: int, chains: int
) -> None:
    item = made(name)
    check_record(item.record)
    assert item.ok, problems(item, "error")
    molecule = item.record["molecules"][0]
    assert molecule["name"] == "protein" and molecule["count"] == 1
    assert molecule["lines"] == [f"file: {name}.prepared.pdb", "forcefield: ff14SB"]
    data = pdb_of(item)
    # An independent system made straight from the prepared file.
    file = app.PDBFile(io.StringIO(data.decode("ascii")))
    system = app.ForceField("amber14/protein.ff14SB.xml").createSystem(file.topology)
    (nonbonded,) = (f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    total = math.fsum(
        nonbonded.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
        for i in range(system.getNumParticles())
    )
    assert total == pytest.approx(molecule["charge"], abs=1e-5)
    assert molecule["charge"] == _expected_charge(data)
    assert charge is None or molecule["charge"] == charge
    assert molecule["atoms"] == system.getNumParticles() == item.record["atoms"]["total"]
    assert atoms is None or molecule["atoms"] == atoms
    bonds = [b for b in file.topology.bonds() if b[0].name == b[1].name == "SG"]
    assert len(bonds) == bridges
    place = file.positions.value_in_unit(unit.nanometer)
    assert all(0.19 < math.dist(place[a.index], place[b.index]) < 0.21 for a, b in bonds)
    assert file.topology.getNumChains() == chains
    # Original heavy atoms are where they were, and nothing was added in silence.
    before, after = rows(deposited(name)), rows(data)
    assert all(math.dist(after[k], v) < 0.0001 for k, v in before.items())
    added = [k for k in after if k not in before]
    if name == "1A8O":
        assert sum(k[1] == "SD" for k in added) == 4
    else:
        assert {k[1] for k in added} <= {"OXT"}


def _expected_charge(data: bytes) -> int:
    """Count charged groups from the atom names, without a force field."""
    groups: dict[str, set[str]] = {}
    names = {}
    for line in data.decode("ascii").splitlines():
        if line.startswith("ATOM"):
            groups.setdefault(line[21:27], set()).add(line[12:16].strip())
            names[line[21:27]] = line[17:20]
    total = 0
    for key, atoms in groups.items():
        name = names[key]
        total += (name == "LYS" and "HZ3" in atoms) + (name == "ARG")
        total += name == "HIS" and {"HD1", "HE2"} <= atoms
        total -= name == "ASP" and "HD2" not in atoms
        total -= name == "GLU" and "HE2" not in atoms
        total += {"H2", "H3"} <= atoms and name not in ("ACE", "NME")
        total -= "OXT" in atoms
    return total


@pytest.mark.parametrize("name", ["1UBQ", "1CRN", "1VII", "3SGB", "1HPX", "1A8O"])
def test_bonded_energies_match_an_independent_system(name: str) -> None:
    from kidepolku._build import _from_system
    from kidepolku._reference import _torsion

    data = pdb_of(made(name))
    found = parameters(data)
    kind = _from_system(
        mm, found.system, "protein", found.names, found.elements, found.shape, "", found.bonds,
        found.residues,
    )  # fmt: skip
    x = np.array(kind.shape)[None]
    ours = {"HarmonicBondForce": 0.0, "HarmonicAngleForce": 0.0}
    for i, j, r0, k in kind.bonds:
        if k is not None:
            ours["HarmonicBondForce"] += 0.5 * k * (math.dist(x[0, i], x[0, j]) - r0) ** 2
    for i, j, end, degrees, k in kind.angles:
        a, b = x[0, i] - x[0, j], x[0, end] - x[0, j]
        angle = math.acos(a @ b / np.linalg.norm(a) / np.linalg.norm(b))
        assert k is not None
        ours["HarmonicAngleForce"] += 0.5 * k * (angle - math.radians(degrees)) ** 2
    table = kind.torsions + kind.impropers
    phi = _torsion(np, x, table)[0]
    ours["PeriodicTorsionForce"] = math.fsum(
        r[6] * (1 + math.cos(r[4] * p - math.radians(r[5])))
        for r, p in zip(table, phi, strict=True)
    )
    file = app.PDBFile(io.StringIO(data.decode("ascii")))
    system = app.ForceField("amber14/protein.ff14SB.xml").createSystem(
        file.topology, constraints=app.HBonds
    )
    for group, force in enumerate(system.getForces()):
        force.setForceGroup(group)
    context = mm.Context(
        system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference")
    )
    context.setPositions(x[0])
    for group, force in enumerate(system.getForces()):
        if type(force).__name__ in ours:
            state = context.getState(getEnergy=True, groups={group})
            energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            assert energy == pytest.approx(ours[type(force).__name__], rel=1e-7, abs=1e-5)


def test_same_input_gives_the_same_bytes() -> None:
    again = prepare(deposited("1A8O"), "1A8O.pdb", choices=MSE)
    assert pdb_of(again) == pdb_of(made("1A8O"))
    assert again.record == made("1A8O").record


def test_every_removal_is_listed() -> None:
    removed = subjects(made("1HPX"), "removed")
    assert "6 waters" in removed and "KNI B:900" in removed
    assert "301 deposited hydrogens" in subjects(made("1VII"), "removed")
    assert "58 waters" in subjects(made("1UBQ"), "removed")
    assert "28 atoms" in subjects(made("1UBQ"), "kept")  # Partial occupancy.


def test_three_sgb_continues_before_chain_i() -> None:
    item = made("3SGB")
    said = problems(item, "warning")
    assert "I:7" in said and "6 residues" in said and "LEU ALA ALA VAL SER VAL" in said
    assert "chain E" not in said
    ends = subjects(item, "assigned")
    assert "I:7" in ends and "I:56" in ends and "E:16" in ends and "E:242" in ends


def test_crystal_copies_are_mentioned() -> None:
    said = problems(made("1A8O"), "warning")
    assert "biological unit" in said and "2 copies of chain A" in said
    assert "LYS A:203" in said  # Three atoms with zero occupancy.


def test_modified_residues_need_a_decision() -> None:
    item = prepare(deposited("1A8O"), "1A8O.pdb")
    assert not item.ok and item.record["molecules"] == []
    assert "MSE A:151" in problems(item, "error")
    assert item.record["choices"]["replace_modified"] is False
    changed = [c for c in made("1A8O").record["changes"] if "MSE" in c["subject"]]
    assert changed and all(c["by"] == "researcher" for c in changed)


def test_cysteines_without_a_bond_get_hydrogens() -> None:
    keep = ["A:3-A:40", "A:4-A:32"]
    item = prepare(deposited("1CRN"), "1CRN.pdb", choices={"disulfides": keep})
    assert item.ok
    lines = pdb_of(item).decode("ascii").splitlines()
    assert sorted(x[21:26] for x in lines if x[12:16].strip() == "HG" and "CYS" in x) == [
        "A  16",
        "A  26",
    ]
    assert sum(b[0].name == b[1].name == "SG" for b in _bonds(item)) == 2
    assert "A:16" in problems(item, "warning")


def _bonds(item: Prepared) -> list[Any]:
    return list(app.PDBFile(io.StringIO(pdb_of(item).decode("ascii"))).topology.bonds())


def test_a_gap_is_never_bonded() -> None:
    data = edited(
        "1UBQ", lambda x: None if x[:4] == "ATOM" and 30 <= int(x[22:26]) <= 33 else x
    )
    item = prepare(data, "gap.pdb")
    assert not item.ok and item.record["molecules"] == []
    said = problems(item, "error")
    assert "LYS A:29" in said and "GLY A:35" not in said and "GLU A:34" in said


def test_a_complete_chain_is_offered_instead() -> None:
    data = edited(
        "1HPX",
        lambda x: (
            None if x[:4] == "ATOM" and x[21] == "A" and 40 <= int(x[22:26]) <= 44 else x
        ),
    )
    item = prepare(data, "gap.pdb")
    assert not item.ok and "chain B" in problems(item, "error")
    alone = prepare(data, "gap.pdb", choices={"chains": ["B"]})
    assert alone.ok and "chain A" in subjects(alone, "removed")


def test_a_jump_in_the_numbers_is_no_gap() -> None:
    def shift(line: str) -> str:
        if line[:4] == "ATOM" and int(line[22:26]) > 40:
            return f"{line[:22]}{int(line[22:26]) + 100:4}{line[26:]}"
        return line

    item = prepare(edited("1UBQ", shift), "jump.pdb")
    assert item.ok and item.record["atoms"]["total"] == 1231


@pytest.mark.parametrize("kept", ["N CA C O", "N CA C O CB"])
def test_rebuilt_side_chains_are_left_handed(kept: str) -> None:
    """PDBFixer alone turns many of these residues into D-amino acids."""
    names = kept.split()
    data = edited(
        "1UBQ",
        lambda x: (
            None
            if x[:4] == "ATOM" and int(x[22:26]) <= 30 and x[12:16].strip() not in names
            else x
        ),
    )
    item = prepare(data, "cut.pdb")
    assert item.ok and item.record["atoms"]["total"] == 1231
    _handed(item, data)
    assert "30 residues" not in subjects(item, "added")  # Glycine needs nothing.
    refused = prepare(data, "cut.pdb", choices={"rebuild_missing": False})
    assert not refused.ok and "missing" in problems(refused, "error")


def _handed(item: Prepared, data: bytes) -> None:
    before = rows(data)
    atoms: dict[str, dict[str, Any]] = {}
    names = {}
    for line in pdb_of(item).decode("ascii").splitlines():
        if line.startswith("ATOM"):
            key = line[21:27]
            names[key] = line[17:20]
            place = np.array([float(line[i : i + 8]) for i in (30, 38, 46)])
            atoms.setdefault(key, {})[line[12:16].strip()] = place
    for key, a in atoms.items():
        centres = [] if names[key] == "GLY" else [("CA", "N", "C", "CB")]
        centres += [("CB", "CA", "OG1", "CG2")] if names[key] == "THR" else []
        centres += [("CB", "CA", "CG1", "CG2")] if names[key] == "ILE" else []
        for c, i, j, k in centres:
            volume = np.dot(np.cross(a[i] - a[c], a[j] - a[c]), a[k] - a[c])
            # Ideal is 2.5 cubic angstrom. Old entries have flatter ones, which stay.
            old = all((key.strip(), n) in before for n in (c, i, j, k))
            assert volume > (0 if old else 1.7), (names[key], key, c)


def test_missing_atoms_of_a_real_entry() -> None:
    item = prepare(deposited("4DFR"), "4DFR.pdb")
    assert item.ok, problems(item, "error")
    _handed(item, deposited("4DFR"))
    added = subjects(item, "added")
    # REMARK 470 of the entry lists the same atoms.
    assert "THR A:68: OG1, CG2" in added and "ARG A:159: CD, NE, CZ, NH1, NH2" in added
    assert "28 side chain atoms in 9 residues" in added
    assert "SER B:135" in problems(item, "warning")  # Held the calcium ion.
    options = {o["setting"]: o for o in item.record["options"]}
    assert [v[0] for v in options["altloc"]["values"]] == ["highest", "A", "B"]


def test_alternate_positions_follow_the_choice() -> None:
    def split(line: str) -> str:
        if line[:4] == "ATOM" and line[22:26] == "  57" and line[12:16].strip() == "OG":
            first = f"{line[:16]}A{line[17:54]}  0.30{line[60:]}"
            second = (
                f"{line[:16]}B{line[17:46]}{float(line[46:54]) + 0.5:8.3f}  0.70{line[60:]}"
            )
            return first + "\n" + second
        return line

    data = edited("1UBQ", split)
    default = prepare(data, "alt.pdb")
    assert "conformer B" in subjects(default, "chosen") and "SER A:57" in str(
        default.record
    )
    chosen = prepare(data, "alt.pdb", choices={"altloc": "A"})
    first, second = rows(pdb_of(default)), rows(pdb_of(chosen))
    assert first["A  57", "OG"][2] - second["A  57", "OG"][2] == pytest.approx(0.5)
    assert [c["by"] for c in chosen.record["changes"] if "conformer" in c["subject"]]


def test_two_residues_at_one_place() -> None:
    """An insertion of another residue type is an alternate, not a second residue."""

    def split(line: str) -> str:
        if line[:4] == "ATOM" and line[22:26] == "  20":  # A serine.
            first = f"{line[:16]}A{line[17:54]}  0.60{line[60:]}"
            if line[12:16].strip() == "OG":
                return first
            return first + f"\n{line[:16]}BALA{line[20:54]}  0.40{line[60:]}"
        return line

    data = edited("1UBQ", split)
    assert "SER A  20" in pdb_of(prepare(data, "mix.pdb")).decode()
    other = pdb_of(prepare(data, "mix.pdb", choices={"altloc": "B"})).decode()
    assert "ALA A  20" in other and "SER A  20" not in other


@pytest.mark.parametrize(
    ("change", "said"),
    [
        (lambda x: None if x[12:26] == " CA  LYS A  27" else x, "backbone"),
        (
            lambda x: (
                f"{x[:30]}  37.000  30.000  10.000{x[54:]}" if x[22:26] == "  40" else x
            ),
            "same place",
        ),
        (lambda x: x.replace("ALA A  28", "UNK A  28"), "UNK A:28"),
        (lambda x: x if x[:4] != "ATOM" or x[13:15] == "CA" else None, "C-alpha"),
        (lambda x: None if x[:4] == "ATOM" else x, "no protein"),
    ],
)
def test_broken_files_name_the_problem(
    change: Callable[[str], str | None], said: str
) -> None:
    try:
        item = prepare(edited("1UBQ", change), "x.pdb")
    except PreparationError as exc:
        assert said in str(exc)
    else:
        assert not item.ok and said in problems(item, "error")


def test_ph_changes_the_forms() -> None:
    low = prepare(deposited("1UBQ"), "1UBQ.pdb", choices={"ph": 3})
    assert (
        low.ok
        and low.record["molecules"][0]["charge"] == _expected_charge(pdb_of(low)) > 10
    )
    assert "HIS A:68" in subjects(low, "assigned") and "ASP A:21" in str(
        low.record["changes"]
    )
    assert "pH" in problems(low, "warning")
    high = prepare(deposited("1UBQ"), "1UBQ.pdb", choices={"ph": 12.5})
    assert high.ok and high.record["molecules"][0]["charge"] == _expected_charge(
        pdb_of(high)
    )
    assert "tyrosine" in problems(high, "warning")


def test_a_charged_form_stays_at_the_end_of_a_chain() -> None:
    """ff14SB has no neutral aspartate as first or last residue."""
    data = edited("1UBQ", lambda x: None if x[:4] == "ATOM" and int(x[22:26]) < 21 else x)
    item = prepare(data, "cut.pdb", choices={"ph": 3})
    assert item.ok and "ASP A:21" in problems(item, "warning")


def test_a_predicted_model_is_called_predicted() -> None:
    def confidence(line: str) -> str | None:
        if line.startswith("TITLE"):
            return (
                "TITLE     ALPHAFOLD MONOMER V2.0 PREDICTION FOR POLYUBIQUITIN-C (P0CG48)"
            )
        if line.startswith(("EXPDTA", "REMARK", "HETATM")):
            return None
        if line[:4] == "ATOM":
            return f"{line[:60]}{40 if int(line[22:26]) > 72 else 95:6.2f}{line[66:]}"
        return line

    item = prepare(edited("1UBQ", confidence), "AF.pdb")
    assert item.record["source"]["origin"] == "predicted"
    assert "A:73-76" in problems(item, "warning")
    assert "predict" in item.record["title"].casefold()
    assert b"THEORETICAL MODEL" in pdb_of(item)
    # The caller knows the origin when the file has no header.
    bare = edited("1UBQ", lambda x: x if x[:4] == "ATOM" else None)
    source = {"database": "AlphaFold DB", "id": "P0CG48", "origin": "predicted"}
    said = prepare(bare, "x.pdb", source=source).record
    assert said["title"].startswith("Predicted model") and said["source"]["id"] == "P0CG48"


def test_several_models_offer_a_choice() -> None:
    body = [x for x in deposited("1VII").decode("ascii").splitlines() if x[:4] == "ATOM"]
    moved = [f"{x[:30]}{float(x[30:38]) + 1:8.3f}{x[38:]}" for x in body]
    lines = ["MODEL        1", *body, "ENDMDL", "MODEL        2", *moved, "ENDMDL", "END"]
    data = "\n".join(lines).encode()
    first = prepare(data, "nmr.pdb")
    second = prepare(data, "nmr.pdb", choices={"model": 2})
    assert first.record["choices"]["model"] == 1 and "model 1" in subjects(first, "chosen")
    one, two = rows(pdb_of(first)), rows(pdb_of(second))
    assert all(two[k][0] - one[k][0] == pytest.approx(1) for k in one)


def test_too_many_atoms_for_the_format(monkeypatch: pytest.MonkeyPatch) -> None:
    for limit in (1000, 1231):  # Before and after the hydrogens are counted.
        monkeypatch.setattr("kidepolku._structure_finish.MAX_ATOMS", limit)
        item = prepare(deposited("1UBQ"), "1UBQ.pdb")
        assert not item.ok and str(limit) in problems(item, "error")


def test_dna_is_removed_and_said() -> None:
    dna = "ATOM   9001  P    DA B   1      90.000  90.000  90.000  1.00  0.00           P"
    data = edited("1UBQ", lambda x: f"{x}\n{dna}" if x[:3] == "TER" else x)
    assert "DA" in subjects(prepare(data, "dna.pdb"), "removed")


@pytest.mark.parametrize(
    "choices",
    [
        {"chain": ["A"]},
        {"chains": ["Z"]},
        {"chains": []},
        {"ph": 15},
        {"ph": True},
        {"rebuild_missing": "yes"},
        {"disulfides": ["A:1-A:2"]},
    ],
)
def test_impossible_choices_are_refused(choices: dict[str, Any]) -> None:
    with pytest.raises(PreparationError):
        prepare(deposited("1CRN"), "1CRN.pdb", choices=choices)


def test_choices_that_no_longer_apply_are_ignored() -> None:
    """The page sends the bonds of a chain that is no longer kept."""
    item = prepare(
        deposited("3SGB"),
        "3SGB.pdb",
        choices={"chains": ["I"], "disulfides": ["E:42-E:58", "I:8-I:38"], "altloc": "A"},
    )
    assert item.ok and item.record["choices"]["disulfides"] == ["I:8-I:38"]


@pytest.mark.parametrize("tail", ["NH2", "NME"])
def test_capped_ends_stay_neutral(tail: str) -> None:
    """Acetyl and amide caps are part of ff14SB and must not turn into charged ends."""
    kept = [x for x in deposited("1VII").decode("ascii").splitlines() if x[:4] == "ATOM"]
    kept = [x for x in kept if x[77] != "H" and int(x[22:26]) <= 50]
    atoms = {(int(x[22:26]), x[12:16].strip()): x for x in kept}

    def renamed(number: int, old: str, name: str, new: str) -> str:
        line = atoms[number, old]
        return f"HETATM{line[6:12]} {new:<3} {name}{line[20:]}"

    first = [renamed(41, "CA", "ACE", "CH3"), renamed(41, "C", "ACE", "C")]
    first += [renamed(41, "O", "ACE", "O")]
    last = [renamed(50, "N", tail, "N")]
    last += [renamed(50, "CA", tail, "C")] if tail == "NME" else []
    body = [x for x in kept if 41 < int(x[22:26]) < 50]
    item = prepare("\n".join([*first, *body, *last, "END"]).encode(), "peptide.pdb")
    assert item.ok, problems(item, "error")
    assert item.record["molecules"][0]["charge"] == _expected_charge(pdb_of(item))
    assert "OXT" not in pdb_of(item).decode() and " H3  LEU" not in pdb_of(item).decode()
    assert "ACE" in subjects(item, "assigned")


def test_names_of_other_programs_are_understood() -> None:
    """CHARMM writes HSE, CD for CD1 of isoleucine and OT1, OT2 at the end."""

    def charmm(line: str) -> str:
        line = line.replace("HIS A  68", "HSE A  68")
        if line[:4] == "ATOM" and line[17:26] == "GLY A  76":
            line = line.replace(" O   GLY", " OT1 GLY").replace(" OXT GLY", " OT2 GLY")
        return line.replace(" CD1 ILE", " CD  ILE")

    item = prepare(edited("1UBQ", charmm), "charmm.pdb")
    assert item.ok, problems(item, "error")
    assert item.record["atoms"]["total"] == 1231 and item.record["atoms"]["added"] == 0
    form = next(c for c in item.record["changes"] if "HIS A:68" in c["subject"])
    assert form["reason"].startswith("HIE") and form["by"] == "source"


def test_two_acids_that_share_a_proton() -> None:
    """The active site of HIV-1 protease holds one proton between two aspartates."""
    assert "ASP A:25 and ASP B:25" in problems(made("1HPX"), "warning")
    data = edited("1HPX", lambda x: x.replace("ASP A  25", "ASH A  25"))
    item = prepare(data, "1HPX.pdb")
    assert "ASP B:25" not in problems(item, "warning")
    before = made("1HPX").record["molecules"][0]["charge"]
    assert item.record["molecules"][0]["charge"] == before + 1
    assert "ASP A:25: neutral aspartic acid" in subjects(item, "assigned")


def split_crambin(line: str, last: int = 36) -> str | None:
    """Make two chains of one, with a disulfide between them. Leave out a few residues."""
    if line[:4] == "ATOM" and int(line[22:26]) > 32:
        return f"{line[:21]}B{line[22:]}" if int(line[22:26]) > last else None
    # The header would still describe one chain.
    return line if line[:6] not in ("SSBOND", "SEQRES", "REMARK") else ""


def test_a_disulfide_between_chains() -> None:
    data = edited("1CRN", split_crambin)
    both = prepare(data, "two.pdb")
    assert both.ok and both.record["choices"]["disulfides"][0] == "A:3-B:40"
    assert sum(b[0].name == b[1].name == "SG" for b in _bonds(both)) == 3
    alone = prepare(data, "two.pdb", choices={"chains": ["A"]})
    assert alone.ok and "CYS B:40" in problems(alone, "warning")
    assert sum(b[0].name == b[1].name == "SG" for b in _bonds(alone)) == 2
    # Two letters for one unbroken chain would put an oxygen on top of a nitrogen.
    whole = prepare(edited("1CRN", lambda x: split_crambin(x, 32)), "two.pdb")
    assert "C of CYS A:32 and N of ILE B:33" in problems(whole, "error")


def test_other_bonds_between_residues_are_refused() -> None:
    x, y, z = rows(deposited("1UBQ"))["A  51", "CD"]

    def link(line: str) -> str:
        if line[:4] == "ATOM" and line[12:26] == " NZ  LYS A  48":
            return f"{line[:30]}{x + 0.8:8.3f}{y + 0.8:8.3f}{z + 0.8:8.3f}{line[54:]}"
        return line

    item = prepare(edited("1UBQ", link), "link.pdb")
    said = problems(item, "error")
    assert not item.ok and "as close as a bond" in said and "NZ of LYS A:48" in said


def test_a_bonded_sugar_is_mentioned() -> None:
    x, y, z = rows(deposited("1UBQ"))["A  60", "ND2"]
    atoms = [("C1", 0.8), ("C2", 2.0), ("O5", 1.4)]
    sugar = "\n".join(
        f"HETATM 90{i:2}  {n}  NAG A 100    {x + d:8.3f}{y + d:8.3f}{z + d:8.3f}  1.00  0.00"
        for i, (n, d) in enumerate(atoms)
    )
    data = edited("1UBQ", lambda line: f"{line}\n{sugar}" if line[:3] == "TER" else line)
    item = prepare(data, "sugar.pdb")
    assert "NAG A:100 was bonded to ASN A:60" in problems(item, "warning")


def test_a_closed_ring_strains_the_plain_residue() -> None:
    """Pyroglutamate closes a ring that glutamate does not have."""
    place = rows(deposited("1UBQ"))
    x, y, z = place["A  34", "N"]

    def close(line: str) -> str | None:
        line = line.replace("GLU A  34", "PCA A  34")
        if line[:4] == "ATOM" and line[22:26] == "  34" and line[12:16].strip() == "OE2":
            return None
        if line[:4] == "ATOM" and line[22:26] == "  34" and line[12:16].strip() == "CD":
            return f"{line[:30]}{x + 0.8:8.3f}{y - 0.8:8.3f}{z + 0.8:8.3f}{line[54:]}"
        return line

    item = prepare(edited("1UBQ", close), "ring.pdb", choices=MSE)
    assert "N and CD of GLU A:34" in problems(item, "warning")


def test_a_mirrored_residue_is_mentioned() -> None:
    """Exchange the places of N and C at one C-alpha, with its hydrogen side."""
    place = {
        n: np.array(v) for (r, n), v in rows(deposited("1UBQ")).items() if r == "A  28"
    }
    normal = np.cross(place["N"] - place["CA"], place["C"] - place["CA"])
    normal /= np.linalg.norm(normal)
    x, y, z = place["CB"] - 2 * normal * ((place["CB"] - place["CA"]) @ normal)

    def mirror(line: str) -> str:
        if line[:4] == "ATOM" and line[12:26] == " CB  ALA A  28":
            return f"{line[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{line[54:]}"
        return line

    item = prepare(edited("1UBQ", mirror), "d.pdb")
    assert "mirrored" in problems(item, "warning") and "ALA A:28" in problems(
        item, "warning"
    )
    # A D-amino acid cannot be replaced by its natural form.
    data = edited("1UBQ", lambda line: mirror(line).replace("ALA A  28", "DAL A  28"))
    assert "no usual amino acid" in problems(prepare(data, "d.pdb"), "error")


def test_openmm_is_named_when_it_is_missing(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setitem(sys.modules, "pdbfixer", None)
    with pytest.raises(PreparationError, match=r"kidepolku\[openmm\]"):
        prepare(deposited("1CRN"), "1CRN.pdb")


def test_an_unprepared_file_is_explained() -> None:
    with pytest.raises(ValueError, match="kidepolku prepare FILE"):
        parameters(deposited("1CRN"))
    with pytest.raises(ValueError, match="HOH"):
        parameters(deposited("1UBQ"))
    gone = [
        x
        for x in pdb_of(made("1UBQ")).decode("ascii").splitlines()
        if not (x[:4] == "ATOM" and x[12:16].strip() == "HZ3" and x[22:26] == "  27")
    ]
    # Lysine without its third hydrogen is a valid neutral form. Without the oxygen it is not.
    gone = [x for x in gone if x[12:26] != " O   GLU A  24"]
    with pytest.raises(ValueError, match="GLU A:24"):
        parameters("\n".join(gone).encode())


def test_parameters_refuse_a_bond_across_a_gap() -> None:
    lines = pdb_of(made("1UBQ")).decode("ascii").splitlines()
    data = "\n".join(x for x in lines if x[:4] != "ATOM" or not 30 <= int(x[22:26]) <= 33)
    with pytest.raises(ValueError, match=r"LYS A:29.*GLU A:34"):
        parameters(data.encode())


def test_residues_keep_their_insertion_codes() -> None:
    found = parameters(pdb_of(made("3SGB")))
    assert {"E:48:VAL", "E:48A:ARG", "E:48B:SER"} <= set(found.residues)
    names = [f"{r}:{n}" for r, n in zip(found.residues, found.names, strict=True)]
    assert len(set(names)) == len(names)
