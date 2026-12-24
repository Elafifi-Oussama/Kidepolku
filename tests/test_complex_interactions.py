"""Known-answer interaction geometry, provenance and local Studio boundaries."""

from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import ComplexRun
from kidepolku._complex_interactions import (
    _graph,
    _pairs,
    _partners,
    _residue_totals,
    _ring_geometry,
    _ring_hits,
)
from kidepolku._complex_stability import _carry_ligand
from kidepolku.studio._stability import stability
from kidepolku.trajectory import AtomIdentity


def test_planes_under_rotation_translation_and_reversal() -> None:
    np = pytest.importorskip("numpy")
    theta = np.arange(6) * np.pi / 3
    ring = np.column_stack((np.cos(theta), np.sin(theta), np.zeros(6))) * 0.14
    other = np.stack(
        [
            ring + [0, 0, 0.37],
            ring[:, [0, 2, 1]] + [0, 0, 0.49],
            ring + [0.26, 0, 0.36],
            ring + [0, 0, 0.65],
        ]
    )
    first = np.repeat(ring[None], 4, axis=0)
    d, angle, hi, lo = _ring_geometry(np, first, other)
    assert d == pytest.approx([0.37, 0.49, 0.4440720662, 0.65])
    assert angle == pytest.approx([0, 90, 0, 0], abs=1e-6)
    assert hi == pytest.approx([0, 0.49, 0.26, 0], abs=1e-12)
    assert lo == pytest.approx([0, 0, 0.26, 0], abs=1e-12)
    parallel, edge = _ring_hits(d, angle, hi, lo)
    assert parallel.tolist() == [True, False, False, False]
    assert edge.tolist() == [False, True, False, False]
    for found, expected in zip(
        _ring_geometry(np, other[:, ::-1, [1, 2, 0]] + 2, first[:, :, [1, 2, 0]] + 2),
        (d, angle, hi, lo),
        strict=True,
    ):
        assert found == pytest.approx(expected, abs=1e-6)
    with pytest.raises(ValueError, match="undefined"):
        _ring_geometry(np, first, other * 0)


def test_ring_limits() -> None:
    assert _ring_hits(0.55, 30.0, 0.2, 0.19) == (True, False)
    assert _ring_hits(0.6, 60.0, 0.5, 0.20) == (False, True)
    assert not any(_ring_hits(0.45, 45.0, 0.1, 0.1))
    assert not any(_ring_hits(0.45, 70.0, 0.3, 0.201))
    assert not any(_ring_hits(0.29, 0.0, 0.0, 0.0))


@pytest.mark.parametrize(
    ("smiles", "charge"), [("C[NH3+]", 1), ("C[O-]", -1), ("CN", 0), ("C[N+](=O)[O-]", 0)]
)
def test_charged_groups_explicit_h_and_carbons(smiles: str, charge: int) -> None:
    chem = pytest.importorskip("rdkit.Chem")
    mol = chem.AddHs(chem.MolFromSmiles(smiles))
    sites = [
        AtomIdentity(i + 1, name, name[0], "A", 1, "ASP")
        for i, name in enumerate(("CB", "CG", "OD1", "OD2"))
    ]
    sites.extend(
        AtomIdentity(i + 5, a.GetSymbol() + str(i + 1), a.GetSymbol(), "B", 1, "LIG")
        for i, a in enumerate(mol.GetAtoms())
    )
    bonds = [(0, 1), (1, 2), (1, 3)] + [
        (4 + b.GetBeginAtomIdx(), 4 + b.GetEndAtomIdx()) for b in mol.GetBonds()
    ]
    p, lig = _partners(sites, bonds, 4, 4, mol)
    assert p.ions == {2: -1, 3: -1}
    assert p.carbon == {0} and not lig.carbon
    assert lig.ions == ({5: charge} if charge else {})
    assert ("salt_bridge" in _pairs(p, lig, 2, 5, 0.4)) == (charge == 1)
    assert _pairs(p, lig, 2, 5, 0.40001) == []
    # A proton on either carboxyl oxygen disqualifies the whole acid group.
    sites.insert(4, AtomIdentity(100, "HD2", "H", "A", 1, "ASP"))
    acid, _ = _partners(sites, [(0, 1), (1, 2), (1, 3), (3, 4)], 5, 5, mol)
    assert not acid.ions


def test_hydrophobic_and_contact_are_distinct() -> None:
    chem = pytest.importorskip("rdkit.Chem")
    mol = chem.AddHs(chem.MolFromSmiles("CC"))
    sites = [
        AtomIdentity(i + 1, name, "C", "A", 2, "ALA") for i, name in enumerate(("CA", "CB"))
    ]
    sites.extend(
        AtomIdentity(i + 3, a.GetSymbol() + str(i + 1), a.GetSymbol(), "B", 1, "LIG")
        for i, a in enumerate(mol.GetAtoms())
    )
    bonds = [(0, 1)] + [
        (2 + b.GetBeginAtomIdx(), 2 + b.GetEndAtomIdx()) for b in mol.GetBonds()
    ]
    p, lig = _partners(sites, bonds, 2, 2, mol)
    assert _pairs(p, lig, 0, 2, 0.4) == ["contact"]
    assert _pairs(p, lig, 1, 2, 0.4) == ["contact", "hydrophobic"]
    assert _pairs(p, lig, 1, 2, 0.45) == ["hydrophobic"]
    assert _pairs(p, lig, 1, 2, 0.45001) == []


def test_no_double_counting() -> None:
    assert _residue_totals(
        [
            dict(residue="A:TYR8", frames=[1, 2, 4]),
            dict(residue="A:TYR8", frames=[0, 1, 4]),
        ],
        5,
    ) == [dict(residue="A:TYR8", occupancy=0.8, longest_samples=3, frames=[0, 1, 2, 4])]


def test_sdf_identity_and_inheritance(tmp_path: Path) -> None:
    chem = pytest.importorskip("rdkit.Chem")
    mol = chem.AddHs(chem.MolFromSmiles("CO"))
    sites = [
        AtomIdentity(i + 1, a.GetSymbol() + str(i + 1), a.GetSymbol(), "B", 1, "LIG")
        for i, a in enumerate(mol.GetAtoms())
    ]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    hashes: dict[str, str] = {}
    run = ComplexRun(
        tmp_path,
        (),
        dict(
            sha256=hashes,
            system=dict(ligand_first_index=0, ligand_sites=len(sites), ligand_charge_e=0),
            review=dict(ligand_charge_e=0, ligand="CO"),
        ),
    )
    out = tmp_path / "next"
    out.mkdir()
    with pytest.raises(ValueError, match="lacks"):
        _graph(run, sites, bonds)
    _carry_ligand(run, out)
    assert not (out / "placed.sdf").exists()
    raw = chem.MolToMolBlock(mol).encode()
    (tmp_path / "placed.sdf").write_bytes(raw)
    hashes["placed.sdf"] = sha256(raw).hexdigest()
    assert _graph(run, sites, bonds).GetNumAtoms() == len(sites)
    _carry_ligand(run, out)
    assert (out / "placed.sdf").read_bytes() == raw
    with pytest.raises(ValueError, match="connectivity"):
        _graph(run, sites, bonds[:-1])
    with pytest.raises(ValueError, match="order"):
        _graph(run, sites[::-1], bonds)
    run.provenance["review"]["ligand_charge_e"] = 1
    with pytest.raises(ValueError, match="charge"):
        _graph(run, sites, bonds)
    (tmp_path / "placed.sdf").write_bytes(raw + b" ")
    with pytest.raises(ValueError, match="Changed"):
        _graph(run, sites, bonds)
    with pytest.raises(ValueError, match="changed"):
        _carry_ligand(run, out)


def test_replay_linked_to_exact_startup(tmp_path: Path) -> None:
    r = stability(dict(action="interaction-example"), tmp_path, {})
    old = stability(dict(action="example"), tmp_path, {})["startup"]
    assert r["source_sha256"] == old["report"]["source_sha256"]
    assert r["sha256"] == old["record"]["sha256"]
    assert r["ligand_ions"] == [dict(serial=20745, charge_e=1)]
    assert len(r["ligand_rings"]) == 3 and r["protein_rings"] == 18
    (s,) = r["stages"]
    assert s["ensemble"] == "NVT" and s["frames"] == 21
    assert s["steps"] == list(range(0, 201, 10))
    assert {k: len(rows) for k, rows in s["pairs"].items()} == dict(
        contact=64, hydrophobic=49, hydrogen=2, salt_bridge=0, parallel=0, edge_face=0
    )
    assert len(s["residues"]["contact"]) == 10 and len(s["residues"]["hydrophobic"]) == 9
    assert s["residues"]["hydrogen"][0]["occupancy"] == 1
    assert [len(row["frames"]) for row in s["pairs"]["hydrogen"]] == [19, 14]
    for kind, old_key in (("contact", "contacts"), ("hydrogen", "hydrogen_geometry")):
        previous = old["report"]["stages"][0][old_key]
        for row, prior in zip(s["pairs"][kind], previous, strict=True):
            assert all(row[k] == v for k, v in prior.items())
    import math

    order = {site["serial"]: i for i, site in enumerate(s["view"]["atoms"])}
    for rows in s["pairs"].values():
        for row in rows:
            a, b = order[row["serials"][0]], order[row["serials"][-1]]
            for d, frame in zip(row["distance_nm"], s["view"]["points_nm"], strict=True):
                assert math.dist(frame[a], frame[b]) == pytest.approx(d, abs=2e-6)


def test_session_and_evidence_required(tmp_path: Path) -> None:
    run = ComplexRun(tmp_path, (), {})
    with pytest.raises(ValueError, match="Missing"):
        run.interactions()
    with patch.object(ComplexRun, "interactions", return_value={"stages": []}) as analyze:
        for bad in (dict(key="x", path="file"), dict(key=str(tmp_path)), dict()):
            with pytest.raises(ValueError):
                stability(dict(action="interactions", **bad), tmp_path, {"x": run})
        analyze.assert_not_called()
        assert stability(dict(action="interactions", key="x"), tmp_path, {"x": run}) == {
            "stages": []
        }
