"""Read-only input checks, explicit decisions and independent exported-site checks."""

import base64
import hashlib
import io
import json
import random
from dataclasses import replace
from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest

from kidepolku import ProteinPreparation, e
from kidepolku.bio import PDBStructure
from kidepolku.bio.complex import brd4_source
from kidepolku.preparation import PreparedProtein
from kidepolku.studio._preparation import protein_preparation

RAW = brd4_source()


@pytest.mark.parametrize(
    ("old", "bad", "error"),
    [
        (b" N   SER A  42", b" N   SER B  42", "named chain"),
        (b"ATOM      2 ", b"ATOM      1 ", "serial"),
        (b"ATOM      4 ", b"REMARK    4 ", "Backbone"),
        (b"  35.982", b"        ", "coordinate"),
        (b"  34.852", b"  44.852", "Peptide"),
        (b"1.00 40.81", b"0.00 40.81", "occupancy"),
        (b" 40.81           N", b" 40.81           H", "hydrogens"),
        (b"SEQRES   1 A  127  SER", b"SEQRES   1 A  127  MET", "SEQRES"),
        (b"ATOM      5 ", b"TER\nATOM      5 ", "chain break"),
        (b"HEADER", b"SSBOND", "reported missing"),
        (b"HEADER", b"REMARK 465     ALA A    41\nHEADER", "reported missing"),
    ],
)
def test_bad_structure_before_loading_engine(old: bytes, bad: bytes, error: str) -> None:
    assert old in RAW
    with (
        patch("kidepolku.preparation.import_module") as loader,
        pytest.raises(ValueError, match=error),
    ):
        ProteinPreparation.from_bytes(RAW.replace(old, bad, 1), altloc="A")
    loader.assert_not_called()


def test_explicit_alternates_and_optional_provider() -> None:
    with pytest.raises(ValueError, match="alternate"):
        ProteinPreparation.from_bytes(RAW)
    with (
        patch("kidepolku.preparation.import_module", side_effect=ImportError),
        pytest.raises(RuntimeError, match="openmm"),
    ):
        ProteinPreparation.example(altloc="A")


@pytest.fixture(scope="module")
def plan() -> ProteinPreparation:
    pytest.importorskip("openmm")
    pytest.importorskip("pdbfixer")
    return ProteinPreparation.example(altloc="A")


def test_review_changes_no_files(tmp_path: Path, plan: ProteinPreparation) -> None:
    path = tmp_path / "input.pdb"
    path.write_bytes(RAW)
    assert ProteinPreparation.open(path, altloc="A").review == plan.review
    assert path.read_bytes() == RAW and list(tmp_path.iterdir()) == [path]
    assert b"LYS A 141    CD   CE   NZ" in RAW
    assert plan.missing_atoms == ("A:141:LYS:CD", "A:141:LYS:CE", "A:141:LYS:NZ")
    assert plan.review["heavy_atoms"] == 1059 and plan.review["residues"] == 127
    assert plan.review["heterogen_atoms_excluded"] == {
        "JQ1": 31,
        "HOH": 208,
        "IOD": 1,
        "DMS": 4,
        "EDO": 12,
    }
    assert len(plan.review["partial_occupancy"]) == 15
    with pytest.raises(ValueError, match="reviewed"):
        plan.prepare(pH=7, seed=42)
    with pytest.raises(ValueError, match="rebuild_missing"):
        plan.prepare(pH=7, seed=42, reviewed=True)
    plan.review["missing_atoms"].clear()
    assert len(plan.missing_atoms) == 3


@pytest.mark.parametrize(
    ("ph", "seed"), [(5, 42), (8.1, 42), (float("nan"), 42), (7, False), (7, 0), (7, 2**31)]
)
def test_bad_settings(plan: ProteinPreparation, ph: float, seed: int) -> None:
    with pytest.raises(ValueError, match="pH|seed"):
        plan.prepare(pH=ph, seed=seed, reviewed=True, rebuild_missing=True)


def test_tampering_and_random_stream(plan: ProteinPreparation) -> None:
    before = random.getstate()
    with pytest.raises(ValueError, match="changed"):
        replace(plan, _data=RAW + b"\n").prepare(
            pH=7, seed=42, reviewed=True, rebuild_missing=True
        )
    with (
        patch("kidepolku.preparation._build", side_effect=ValueError("test crash")),
        pytest.raises(ValueError, match="test crash"),
    ):
        plan.prepare(pH=7, seed=42, reviewed=True, rebuild_missing=True)
    assert random.getstate() == before


@pytest.fixture(scope="module")
def prepared(plan: ProteinPreparation) -> PreparedProtein:
    before = random.getstate()
    model = plan.prepare(pH=7, seed=42, reviewed=True, rebuild_missing=True)
    assert random.getstate() == before
    return model


def test_output_integrity(prepared: PreparedProtein, tmp_path: Path) -> None:
    p = prepared.provenance
    assert p["variants"] == {"A:77:HIS": "HID"}
    assert p["templates"]["A:77:HIS"] == "HID"
    assert prepared.charge == 1 * e
    assert p["atoms"] == 2121 and p["hydrogens_added"] == 1059
    assert len(prepared.bonds) == 2151
    assert b"HETATM" not in prepared.pdb
    assert hashlib.sha256(prepared.pdb).hexdigest() == p["output_sha256"]
    assert hashlib.sha256(RAW).hexdigest() == p["review"]["source_sha256"]
    path = prepared.save(tmp_path / "prepared")
    assert (path / "protein.pdb").read_bytes() == prepared.pdb
    assert json.loads((path / "preparation.json").read_bytes()) == p
    with pytest.raises(FileExistsError):
        prepared.save(path)


def test_mdanalysis_readback(prepared: PreparedProtein) -> None:
    mda = pytest.importorskip("MDAnalysis")
    src = mda.Universe(io.StringIO(RAW.decode()), format="PDB").select_atoms(
        "record_type ATOM and not altLoc B"
    )
    out = mda.Universe(io.StringIO(prepared.pdb.decode()), format="PDB").atoms
    heavy = {
        (a.chainID, a.resid, a.resname, a.name): tuple(a.position)
        for a in out
        if a.element != "H"
    }
    assert len(heavy) == 1062
    for a in src:
        assert heavy[(a.chainID, a.resid, a.resname, a.name)] == tuple(a.position)
    assert len(src) == 1059 and len(out) == 2121


def test_protonation_change(plan: ProteinPreparation, prepared: PreparedProtein) -> None:
    other = plan.prepare(pH=6, seed=42, reviewed=True, rebuild_missing=True)
    assert other.provenance["variants"] == {"A:77:HIS": "HIP"}
    assert other.provenance["hydrogens_added"] == 1060
    assert other.charge == 2 * e
    assert b" HE2 HIS A  77" in other.pdb and b" HE2 HIS A  77" not in prepared.pdb


def test_protein_only_no_missing(prepared: PreparedProtein) -> None:
    # Already complete heavy sites need no permission to rebuild missing atoms.
    raw = b"".join(
        a._record
        for a in PDBStructure.from_bytes(prepared.pdb).sites
        if a._record[76:78].strip() != b"H"
    )
    plan = ProteinPreparation.from_bytes(raw)
    assert not plan.missing_atoms and plan.review["sequence_matches"] is None
    assert plan.prepare(pH=8, seed=42, reviewed=True).provenance["atoms"] == 2121


def test_studio_review_binding(plan: ProteinPreparation, prepared: PreparedProtein) -> None:
    options: dict[str, Any] = dict(source="pdb", file=base64.b64encode(RAW).decode())
    assert protein_preparation(dict(options, action="options"))["labels"] == ("A", "B")
    settings = dict(options, pH=7, seed=42, altloc="A")
    review = protein_preparation(dict(settings, action="review"))
    assert review["review"] == plan.review
    build = dict(
        settings,
        action="build",
        review_id=review["review_id"],
        rebuild_missing=True,
        reviewed=True,
    )
    for field, value in (("seed", 43), ("pH", 6), ("altloc", "B")):
        with pytest.raises(ValueError, match="changed"):
            protein_preparation({**build, field: value})
    with pytest.raises(ValueError, match="required"):
        protein_preparation(dict(build, path="/unused"))
    result = protein_preparation(build)
    assert result["pdb"].encode() == prepared.pdb
    assert len(result["groups"]["A:141:LYS"]) == 22
    assert sum(a["deposited"] for a in result["groups"]["A:141:LYS"]) == 6


def test_interaction_overlay_requires_matching_model(prepared: PreparedProtein) -> None:
    from kidepolku import ProteinComplex, nm

    model = ProteinComplex.example()
    report = model.interactions(within=0.4 * nm, hydrogens=prepared)
    assert (
        report.provenance["hydrogens"]["protein_sha256"]
        == prepared.provenance["output_sha256"]
    )
    assert report.provenance["hydrogens"]["usable_hydrogens"] == 228
    if (
        prepared.provenance["output_sha256"]
        == model.interactions(within=0.4 * nm, hydrogens="recorded").provenance[
            "hydrogens"
        ]["protein_sha256"]
    ):
        assert (
            report.contacts
            == model.interactions(within=0.4 * nm, hydrogens="recorded").contacts
        )
    for bad in (
        replace(prepared, pdb=prepared.pdb + b" "),
        replace(prepared, bonds=prepared.bonds[:-1]),
    ):
        with pytest.raises(ValueError, match="differs"):
            model.interactions(within=0.4 * nm, hydrogens=bad)
    with pytest.raises(ValueError, match="differs"):
        ProteinComplex.from_bytes(RAW, ligand="A:1", altloc="B").interactions(
            within=0.4 * nm, hydrogens=prepared
        )
