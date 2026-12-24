"""Known-site redocking controls, explicit model choices and conversion failures."""

import json
import math
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import (
    Docking,
    LigandPreparation,
    ProteinComplex,
    ProteinPreparation,
    angstrom,
    kJ_per_mol,
    nm,
)
from kidepolku._pdbqt import poses
from kidepolku.docking import _rmsd
from kidepolku.studio._docking import display, docking

_PDBQT = """REMARK INDEX MAP 2 1 1 2
ATOM      1  C   UNL     1       3.100  -1.087   0.147  1.00  0.00    +0.309 C
ATOM      2  O   UNL     1       2.000  -2.202   0.103  1.00  0.00    -0.309 OA
"""
_POSE = "MODEL 1\nREMARK VINA RESULT: -1.200 0.0 0.0\n" + _PDBQT + "ENDMDL\n"
_E = [[-1.2, -1.2, 0.0, 0.0, 0.0]]


def _require() -> None:
    for name in ("vina", "meeko", "rdkit", "pdbfixer", "openmm"):
        pytest.importorskip(name)


def test_engine_optional() -> None:
    with patch("kidepolku.docking.version", return_value="0"):
        with pytest.raises(RuntimeError, match=r"kidepolku\[docking\]"):
            Docking.example()


def test_rmsd_in_receptor_frame() -> None:
    coords = [(0.0, 0.0, 0.0), (0.1, 0.0, 0.0)]
    assert _rmsd(coords, [coords[::-1], coords]) == 0 * nm
    moved = [(x, y + 0.2, z) for x, y, z in coords]
    assert _rmsd(moved, [coords, coords[::-1]]).value == pytest.approx(0.2)


def test_reorder_pdbqt() -> None:
    score, xyz = poses(_POSE, _PDBQT, _E, 2)[0]
    assert score == -1.2 and xyz == [(2.0, -2.202, 0.103), (3.1, -1.087, 0.147)]


@pytest.mark.parametrize(
    ("old", "bad"),
    [
        ("ENDMDL", ""),
        ("2 1 1 2", "2 1 2 2"),
        ("2 1 1 2", "1 1 2 2"),
        ("MODEL 1", "MODEL 2"),
        (" 3.100", "   nan"),
        (" O   UNL", " C   UNL"),
        ("-1.200", "-1.300"),
        ("ATOM      2", "ATOM      1"),
    ],
)
def test_bad_pose(old: str, bad: str) -> None:
    with pytest.raises(ValueError):
        poses(_POSE.replace(old, bad), _PDBQT, _E, 2)


def test_dock_review(tmp_path: Path) -> None:
    _require()
    d = Docking.example()
    assert d.review["center_nm"] == [2.84665, 1.5043, -0.2523]
    assert d.review["ligand"]["charge_e"] == 1
    with pytest.raises(ValueError, match="confirm"):
        d.run(seed=42)
    with pytest.raises(ValueError, match="seed"):
        d.run(seed=True, reviewed=True)
    with pytest.raises(ValueError, match="exhaustiveness"):
        d.run(seed=1, exhaustiveness=0, reviewed=True)
    data = dict(action="review", seed=42, exhaustiveness=8, ligand="jq1")
    review = docking(data, tmp_path, {})
    run = dict(data, action="run", review_id=review["review_id"], reviewed=True)
    for change in (
        dict(seed=1),
        dict(exhaustiveness=4),
        dict(reviewed=False),
        dict(path="no"),
        dict(ligand="expired"),
    ):
        with pytest.raises(ValueError):
            docking({**run, **change}, tmp_path, {})
    assert not list(tmp_path.iterdir())


def test_own_ligand_and_receptor(tmp_path: Path) -> None:
    _require()
    c = ProteinComplex.example()
    p = ProteinPreparation.example(altloc="A").prepare(
        pH=7, seed=42, reviewed=True, rebuild_missing=True
    )
    ligand = LigandPreparation.from_smiles("CCO").prepare(form="as supplied", reviewed=True)
    d = Docking.at_ligand(c, receptor=p, ligand=ligand, box_size=22 * angstrom)
    assert not d.review["control"] and d.review["side_nm"] == 2.2
    with pytest.raises(ValueError, match="hash"):
        Docking.at_ligand(
            c, receptor=replace(p, pdb=p.pdb + b" "), ligand=ligand, box_size=2 * nm
        )
    with pytest.raises(ValueError, match="SDF"):
        Docking.at_ligand(
            c, receptor=p, ligand=replace(ligand, sdf=ligand.sdf + b" "), box_size=2 * nm
        )
    with pytest.raises(ValueError, match="box"):
        Docking.at_ligand(c, receptor=p, ligand=ligand, box_size=2 * angstrom)
    result = d.run(seed=19, reviewed=True, exhaustiveness=1, directory=tmp_path)
    assert result.poses and all(x.rmsd is None for x in result.poses)
    assert display(result)["reference"] is None
    assert (tmp_path / "ligand.sdf").read_bytes() == ligand.sdf


def test_real_redocking(tmp_path: Path) -> None:
    _require()
    align = pytest.importorskip("rdkit.Chem.rdMolAlign")
    chem = pytest.importorskip("rdkit.Chem")
    run = Docking.example().run(seed=42, reviewed=True, directory=tmp_path)
    evidence = json.loads((tmp_path / "docking.json").read_text())
    for name, digest in evidence["sha256"].items():
        assert sha256((tmp_path / name).read_bytes()).hexdigest() == digest
    assert evidence["search"]["box_angstrom"] == [22] * 3
    assert 1 <= len(run.poses) <= 5
    assert run.poses[0].rmsd is not None and run.poses[0].rmsd.value < 0.2
    sites = {a.name: a for a in ProteinComplex.example().ligand}
    # Independent atom-symmetry search without any rigid fit.
    reference = chem.MolFromMolFile(str(tmp_path / "ligand.sdf"))
    for i, name in enumerate(evidence["ligand_order"]):
        reference.GetConformer().SetAtomPosition(
            i, [v.to(angstrom).value for v in sites[name].position]
        )
    for pose in run.poses:
        assert math.isfinite(pose.score_kcal_per_mol)
        assert pose.score.to(kJ_per_mol).value == pytest.approx(
            4.184 * pose.score_kcal_per_mol
        )
        probe = chem.Mol(reference)
        for i, a in enumerate(pose.structure.ligand):
            probe.GetConformer().SetAtomPosition(
                i, [v.to(angstrom).value for v in a.position]
            )
        assert pose.rmsd is not None
        assert pose.rmsd.value == pytest.approx(
            align.CalcRMS(probe, reference) / 10, abs=1e-10
        )
    report = display(run)
    assert report["reference"] and len(report["frames"]) == len(run.poses)
    assert all(f["tests"] == [] and "recorded" not in f for f in report["frames"])
