"""Offline PubChem-to-geometry tests with deliberately small synthetic responses."""

import json
import shutil
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import XTB, Ligand, Molecule, PySCF, QuantumStudy, nm
from kidepolku.bio import BioError

pytest.importorskip("rdkit")


def lookup(path: Path, smiles: str | None = "CC(=O)C", formula: str = "C3H6O") -> Ligand:
    fields = dict(CID=180, MolecularFormula=formula, Charge=0, SMILES=smiles)
    data = json.dumps(dict(PropertyTable=dict(Properties=[fields]))).encode()
    with patch("kidepolku.bio._cache._download", return_value=(data, None)):
        return Ligand.from_pubchem("acetone", cache_dir=path)


def plan(ligand: Ligand) -> QuantumStudy:
    return ligand.quantum(
        confirm_cid=180, seed=42, method="GFN2-xTB", charge=0, multiplicity=1
    )


def test_confirmed_cached_graph(tmp_path: Path) -> None:
    ligand = lookup(tmp_path)
    job = plan(ligand)
    with patch("kidepolku.bio._cache._download") as fetch:
        cached = Ligand.from_pubchem("acetone", cache_dir=tmp_path, offline=True)
        assert plan(cached).fingerprint == job.fingerprint
        fetch.assert_not_called()
    assert job.pubchem and job.pubchem.record_sha256 == ligand.assets[0].sha256
    assert (job.electrons, job.active_electrons) == (32, 24)
    assert len(job.molecule.atoms) == 10 and len(job.molecule.bonds) == 9
    other = cached.quantum(
        confirm_cid=180, seed=42, method="RHF", basis="6-31G", charge=0, multiplicity=1
    )
    assert job.centers == other.centers
    assert json.loads(other.translate(backend=PySCF()))["molecule"]["charge"] == 0
    assert job.fingerprint != other.fingerprint


def test_reject_changed_identity(tmp_path: Path) -> None:
    record = lookup(tmp_path)
    for field in (
        replace(record, cid=181),
        replace(record, formula="C3H8O"),
        replace(record, smiles="CCCO"),
        replace(record, assets=()),
        replace(record, assets=(replace(record.assets[0], data=b"other"),)),
    ):
        with pytest.raises(BioError):
            plan(field)
    for cid, seed, charge in [(181, 42, 0), (180, 42, 1), (180, 0, 0)]:
        with pytest.raises(BioError):
            record.quantum(
                confirm_cid=cid, seed=seed, method="GFN2-xTB", charge=charge, multiplicity=1
            )
    record.assets[0].path.write_bytes(b"stale")
    with pytest.raises(BioError, match="cache"):
        Ligand.from_pubchem("acetone", cache_dir=tmp_path, offline=True)


@pytest.mark.parametrize(
    "smiles,formula",
    [
        (None, "C3H6O"),
        ("CO", "C3H6O"),
        ("C.O", "CH6O"),
        ("CC(O)CC", "C4H10O"),
        ("FC=CF", "C2H2F2"),
        ("[CH3]", "CH3"),
        ("[13CH4]", "CH4"),
        ("[NH4+]", "H4N+"),
        ("CCl", "CH3Cl"),
        ("CC invalid", "C2H6"),
    ],
)
def test_bad_structure(tmp_path: Path, smiles: str | None, formula: str) -> None:
    with pytest.raises(BioError):
        plan(lookup(tmp_path, smiles, formula))


def test_stereo_rechecked_before_launch(tmp_path: Path) -> None:
    job = plan(lookup(tmp_path, "CC[C@H](C)O", "C4H10O"))
    mirror = Molecule(
        [
            replace(atom, position=(-atom.position[0], atom.position[1], atom.position[2]))
            for atom in job.molecule.atoms
        ]
    )
    with pytest.raises(BioError, match="stereochemistry"):
        replace(job, molecule=mirror).run(backend=XTB(directory=tmp_path / "refused"))
    sites = list(job.molecule.atoms)
    sites[0] = replace(sites[0], position=(2 * nm, 2 * nm, 2 * nm))
    with pytest.raises(BioError, match="connectivity"):
        replace(job, molecule=Molecule(sites)).run(
            backend=XTB(directory=tmp_path / "refused")
        )
    assert not (tmp_path / "refused").exists()


@pytest.mark.skipif(not shutil.which("xtb"), reason="Optional xTB executable")
def test_acetone_optimization(tmp_path: Path) -> None:
    record = lookup(tmp_path / "db")
    job = plan(record)
    result = job.optimize(backend=XTB(directory=tmp_path / "opt"))
    assert result.energy_change.value == pytest.approx(-12.658, abs=0.02)
    assert [a.symbol for a in result.molecule.atoms] == [
        a.symbol for a in job.molecule.atoms
    ]
    for folder in (result.directory, result.final.directory, result.initial.directory):
        info = json.loads((folder / "provenance.json").read_text())
        origin = info["parameters"]["pubchem"]
        assert origin["cid"] == 180 and origin["seed"] == 42
        assert origin["record_sha256"] == record.assets[0].sha256
        assert origin["url"] == record.assets[0].url

    followup = result.quantum(method="RHF", basis="6-31G")
    assert followup.pubchem == job.pubchem
    assert (followup.charge, followup.multiplicity) == (job.charge, job.multiplicity)
    assert followup.molecule == result.molecule and followup.molecule != job.molecule
    assert result.final_study.fingerprint in followup.source
    assert json.loads(followup.translate(backend=PySCF()))["molecule"][
        "atom"
    ] == json.loads(json.dumps(result.final_study.centers))


@pytest.mark.parametrize("smiles", ["F/C=C/F", "F/C=C\\F"])
def test_double_bond_stereo(tmp_path: Path, smiles: str) -> None:
    graph = plan(lookup(tmp_path, smiles, "C2H2F2"))
    assert graph.pubchem and graph.pubchem.smiles == smiles
    assert len(graph.molecule.atoms) == 6
