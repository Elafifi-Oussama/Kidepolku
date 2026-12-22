"""V08. Alternate sites in a synthetic asymmetric unit, with no protein repair."""

import hashlib
import json
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import nm
from kidepolku.bio import BioError, PDBStructure, Protein, restore_atom_records

PDB = Path(__file__).parent / "fixtures" / "trajectory" / "altloc.pdb"
MIXED = {"A:7": "B", "A:7:B": "A"}


def atom_records(data: bytes) -> list[bytes]:
    return [
        row
        for row in data.splitlines(keepends=True)
        if row.startswith((b"ATOM  ", b"HETATM"))
    ]


def test_sites_and_units() -> None:
    structure = PDBStructure.open(PDB)
    assert structure.source_sha256 == hashlib.sha256(PDB.read_bytes()).hexdigest()
    assert len(structure.sites) == 17
    assert [
        (s.residue, s.residue_name, s.atom_name, s.altloc, s.occupancy)
        for s in structure.alternates
    ] == [
        ("A:7", "SER", "CB", "A", 0.60),
        ("A:7", "SER", "CB", "B", 0.40),
        ("A:7", "SER", "OG", "A", 0.60),
        ("A:7", "SER", "OG", "B", 0.40),
        ("A:7:B", "CYS", "CB", "B", 0.75),
        ("A:7:B", "CYS", "SG", "B", 0.75),
        ("A:7:B", "CYS", "CB", "A", 0.25),
        ("A:7:B", "CYS", "SG", "A", 0.25),
    ]
    assert all(x.unit == nm for site in structure.sites for x in site.position)
    assert all(site.b_factor.unit == nm**2 for site in structure.sites)
    a, b = structure.alternates[:2]
    assert a.position == (0.0312 * nm, 0.4087 * nm, 0.2541 * nm)
    assert b.position == (0.0256 * nm, 0.398 * nm, 0.2808 * nm)
    assert (a.b_factor.value, b.b_factor.value) == (0.20, 0.30)


@pytest.mark.parametrize(
    ("choice", "discarded"),
    [("A", [5, 7, 12, 13]), ("B", [4, 6, 14, 15]), (MIXED, [4, 6, 12, 13])],
)
def test_choice_and_exact_round_trip(
    choice: str | dict[str, str], discarded: list[int], tmp_path: Path
) -> None:
    rows = atom_records(PDB.read_bytes())
    original = b"".join(rows)
    structure = PDBStructure.open(PDB)
    selected = structure.choose_altloc(choice)
    assert (
        len({(s.residue, s.atom_name) for s in selected.sites}) == len(selected.sites) == 13
    )
    assert selected.records == b"".join(
        row for i, row in enumerate(rows) if i not in discarded
    )
    assert len(structure.sites) == 17
    # Use only the kept rows and the serialized map, including the water HETATM.
    chosen = tmp_path / "chosen.pdb"
    sidecar = tmp_path / "map.json"
    chosen.write_bytes(selected.records)
    sidecar.write_text(json.dumps(selected.provenance))
    saved = json.loads(sidecar.read_text())
    assert saved["source_sha256"] == structure.source_sha256
    assert saved["assembly"] == "asymmetric_unit"
    assert saved["choices"] == (
        {"A:7": choice, "A:7:B": choice} if isinstance(choice, str) else MIXED
    )
    assert [row["index"] for row in saved["discarded"]] == discarded
    assert [row["record"].encode() for row in saved["discarded"]] == [
        rows[i] for i in discarded
    ]
    assert restore_atom_records(chosen.read_bytes(), saved) == original


def test_exact_bytes_without_source_file(tmp_path: Path) -> None:
    path = tmp_path / "padded.pdb"
    records = b"  \r\n".join(row.rstrip() for row in atom_records(PDB.read_bytes()))
    path.write_bytes(records)
    selected = PDBStructure.open(path).choose_altloc(MIXED)
    path.unlink()
    assert restore_atom_records(selected.records, selected.provenance) == records


def test_downloaded_path_preserves_source_digest(tmp_path: Path) -> None:
    header = b"HEADER".ljust(62) + b"1XYZ\n"
    data = header + PDB.read_bytes().split(b"\n", 1)[1]
    with patch("kidepolku.bio._cache._download", return_value=(data, None)):
        sample = Protein.from_rcsb("1XYZ", cache_dir=tmp_path)
    selected = PDBStructure.open(sample.path).choose_altloc(MIXED)
    assert selected.provenance["source_sha256"] == sample.assets[0].sha256
    assert sample.path.read_bytes() == data


def test_mdanalysis_reference(tmp_path: Path) -> None:
    mda = pytest.importorskip("MDAnalysis")
    raw = mda.Universe(str(PDB)).atoms
    structure = PDBStructure.open(PDB)
    selected = structure.choose_altloc(MIXED)
    # Independent mask using MDAnalysis identifiers, not Kidepolku's row indices.
    reference = raw[
        [
            i
            for i, a in enumerate(raw)
            if not a.altLoc
            or (a.resname == "SER" and a.altLoc == "B")
            or (a.resname == "CYS" and a.altLoc == "A")
        ]
    ]
    assert len(raw) == 17 and len(reference) == 13
    path = tmp_path / "chosen.pdb"
    path.write_bytes(selected.records)
    reread = mda.Universe(str(path)).atoms
    assert reread.ids.tolist() == reference.ids.tolist()
    for sites, atoms in [(structure.sites, raw), (selected.sites, reference)]:
        for site, atom in zip(sites, atoms, strict=True):
            assert (site.residue_name, site.atom_name, site.altloc) == (
                atom.resname,
                atom.name,
                atom.altLoc,
            )
            assert site.occupancy == pytest.approx(atom.occupancy, abs=1e-7)
            assert site.b_factor.value == pytest.approx(atom.tempfactor / 100, abs=1e-7)
            for x, y in zip(site.position, atom.position, strict=True):
                assert x.value == pytest.approx(float(y) / 10, rel=0, abs=1e-7)


@pytest.mark.parametrize(
    "choice",
    ["", "C", "a", {}, {"A:7": "B"}, {**MIXED, "W:9": "A"}, {**MIXED, "A:7:B": "C"}],
)
def test_no_implicit_or_incomplete_choices(choice: str | dict[str, str]) -> None:
    with pytest.raises(BioError, match="label|altloc"):
        PDBStructure.open(PDB).choose_altloc(choice)


@pytest.mark.parametrize(
    ("old", "bad", "error"),
    [
        (b" OG BSER", b" OG CSER", "Inconsistent altloc"),
        (b" CB BSER", b" CB ASER", "Duplicate atom"),
        (b" CB BSER", b" CB  SER", "Duplicate atom"),
        (b" CA  SER", b" N   SER", "Duplicate atom"),
        (b" OG ASER", b" OG ATHR", "Conflicting residue"),
        (b"0.40 30.00", b"0.41 30.00", "Occupancy sum"),
        (b"  0.60 20.00", b" -0.10 20.00", "Occupancy outside"),
        (b"1.00  9.12", b"1.01  9.12", "Occupancy outside"),
        (b"0.40 30.00", b"     30.00", "occupancy"),
        (b"0.40 30.00", b"0.40      ", "B-factor"),
        (b"  -1.020", b"        ", "coordinate"),
        (b"   3.980", b"     NaN", "coordinate"),
        (b"   2.808", b"     inf", "coordinate"),
        (b"  12.148", b"        ", "coordinate"),
    ],
)
def test_refuse_before_choice(tmp_path: Path, old: bytes, bad: bytes, error: str) -> None:
    original = PDB.read_bytes()
    assert original.count(old) == 1 and len(old) == len(bad)
    path = tmp_path / "bad.pdb"
    path.write_bytes(original.replace(old, bad))
    with pytest.raises(BioError, match=error):
        PDBStructure.open(path)


def test_refuse_assembly_expansion_before_read(tmp_path: Path) -> None:
    for assembly in ("biological", "symmetry_mates", "assembly_1"):
        with pytest.raises(BioError, match="asymmetric unit"):
            PDBStructure.open(tmp_path / "absent", assembly=assembly)
    with pytest.raises(BioError, match="symmetry mates"):
        PDBStructure.open(tmp_path / "absent", symmetry_mates=True)


def test_refuse_multiple_models(tmp_path: Path) -> None:
    path = tmp_path / "multi.pdb"
    rows = b"".join(atom_records(PDB.read_bytes()))
    path.write_bytes(
        b"MODEL        1\n" + rows + b"ENDMDL\nMODEL        2\n" + rows + b"ENDMDL\n"
    )
    with pytest.raises(BioError, match="one PDB model"):
        PDBStructure.open(path)


def test_tampering() -> None:
    picked = PDBStructure.open(PDB).choose_altloc(MIXED)
    with pytest.raises(BioError, match="Selected PDB records"):
        restore_atom_records(picked.records.replace(b"1.020", b"1.021"), picked.provenance)
    saved = json.loads(json.dumps(picked.provenance))
    saved["discarded"][0]["record"] = saved["discarded"][0]["record"].replace(
        "20.00", "20.01"
    )
    with pytest.raises(BioError, match="hash check"):
        restore_atom_records(picked.records, saved)
    with pytest.raises(BioError, match="Inconsistent"):
        restore_atom_records(
            picked.records, {**picked.provenance, "choices": dict.fromkeys(MIXED, "A")}
        )


def test_different_label_sets_between_chains_and_partial_occupancy(tmp_path: Path) -> None:
    # Same sequence number, different chain. Sum below one is not renormalized.
    path = tmp_path / "partial.pdb"
    path.write_bytes(
        PDB.read_bytes()
        .replace(b"CYS A   7B", b"CYS B   7 ")
        .replace(b" BCYS", b" CCYS")
        .replace(b"0.75", b"0.70")
    )
    structure = PDBStructure.open(path)
    with pytest.raises(BioError, match="B:7"):
        structure.choose_altloc("B")
    chosen = structure.choose_altloc({"A:7": "B", "B:7": "C"})
    assert [s.occupancy for s in chosen.sites if s.altloc] == [0.4, 0.4, 0.7, 0.7]
    assert restore_atom_records(chosen.records, chosen.provenance) == b"".join(
        atom_records(path.read_bytes())
    )


def test_no_alternates(tmp_path: Path) -> None:
    path = tmp_path / "common.pdb"
    path.write_bytes(b"MODEL        1\n" + atom_records(PDB.read_bytes())[0] + b"ENDMDL\n")
    structure = PDBStructure.open(path)
    assert not structure.alternates
    with pytest.raises(BioError, match="No labelled"):
        structure.choose_altloc("A")
