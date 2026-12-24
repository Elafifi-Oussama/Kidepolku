"""Known controls for whole-chain analysis and offline molecular views."""

import base64
import gzip
import hashlib
import json
import math
import tempfile
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import Trajectory, nm
from kidepolku.studio import _server
from kidepolku.studio._analysis import analyze
from kidepolku.studio._science import Data
from kidepolku.studio._server import Session

ROOT = Path(__file__).parent / "fixtures" / "trajectory"
ASSETS = Path(_server.__file__).parent


def _chain(*, displaced: bool = False) -> tuple[bytes, bytes, bytes]:
    pytest.importorskip("MDAnalysis")
    pdb = (ROOT / "backbone.pdb").read_bytes()
    path = (ROOT / "backbone.dcd").read_bytes()
    evidence = json.loads((ROOT / "backbone.dcd.atoms.json").read_bytes())
    # The existing RMSF fixture deliberately moves one oxygen in frame 3.
    # Write a separate rigid three-frame control and retain the original for rejection.
    if not displaced:
        dcd = pytest.importorskip("MDAnalysis.lib.formats.libdcd")
        with tempfile.TemporaryDirectory() as tmp:
            dst = Path(tmp) / "rigid.dcd"
            with (
                dcd.DCDFile(str(ROOT / "backbone.dcd")) as src,
                dcd.DCDFile(str(dst), "w") as out,
            ):
                out.write_header(**src.header)
                for _ in range(3):
                    frame = src.read()
                    out.write(frame.xyz, frame.unitcell)
            path = dst.read_bytes()
        evidence["dcd_sha256"] = hashlib.sha256(path).hexdigest()
        evidence["image_flags"] = evidence["image_flags"][:3]
    # Three synthetic N-CA-C-O groups in a single peptide chain.
    bonds = [(i + j, i + j + 1) for i in (1, 5, 9) for j in range(3)] + [(3, 5), (7, 9)]
    evidence["analysis"] = dict(
        pdb_sha256=hashlib.sha256(pdb).hexdigest(),
        masses_g_mol=[14, 12, 12, 16] * 3,
        bonds=bonds,
    )
    return pdb, path, json.dumps(evidence).encode()


@pytest.fixture
def chain(tmp_path: Path) -> Trajectory:
    for name, payload in zip(("t.pdb", "t.dcd", "t.dcd.atoms.json"), _chain(), strict=True):
        (tmp_path / name).write_bytes(payload)
    return Trajectory.open(tmp_path / "t.pdb", tmp_path / "t.dcd")


def _request(metric: str, **settings: object) -> Data:
    return (
        dict(
            metric=metric,
            source="dcd",
            trusted=True,
            whole=True,
            files=[base64.b64encode(b).decode() for b in _chain()],
        )
        | settings
    )


def test_protein_provider_is_optional(chain: Trajectory) -> None:
    with patch("kidepolku._protein.import_module", side_effect=ImportError):
        with pytest.raises(ValueError, match="mdtraj"):
            chain.protein(whole=True)
    with pytest.raises(ValueError, match="whole"):
        chain.protein(whole=False)
    with pytest.raises(ValueError, match="writer bond"):
        replace(chain, site_data=None).protein(whole=True)


@pytest.mark.parametrize(
    "error",
    ["gap", "missing bond", "multiple chains", "missing site", "split", "duplicate"],
)
def test_corrupt_mapped_chain(chain: Trajectory, error: str) -> None:
    pytest.importorskip("mdtraj")
    atoms = list(chain.atoms)
    data = chain.site_data
    assert data is not None
    if error == "gap":
        atoms[-4:] = [replace(a, resid=5) for a in atoms[-4:]]
    elif error == "missing bond":
        data = replace(data, bonds=tuple(edge for edge in data.bonds if edge != (3, 5)))
    elif error == "multiple chains":
        atoms[0] = replace(atoms[0], chain="B")
    elif error == "missing site":
        atoms[1] = replace(atoms[1], name="CB")
    elif error == "duplicate":
        atoms[1] = replace(atoms[1], name="N")
    else:
        f = chain.frames[0]
        chain = replace(
            chain,
            frames=(
                replace(f, positions=(f.positions[9], *f.positions[1:])),
                *chain.frames[1:],
            ),
        )
    broken = replace(
        chain,
        atoms=tuple(atoms),
        site_data=replace(data, atoms=tuple(atoms)),
        frames=tuple(replace(f, atoms=tuple(atoms)) for f in chain.frames),
    )
    with pytest.raises(ValueError):
        broken.protein(whole=True)


def test_torsion_order_and_simplified_dssp(chain: Trajectory) -> None:
    pytest.importorskip("mdtraj")
    p = chain.protein(whole=True)
    assert p.secondary_structure() == ("CCC",) * 3
    angles = p.ramachandran()
    assert angles.labels == ("A GLY2",)
    for row in angles.phi + angles.psi:
        assert len(row) == 1 and abs(row[0]) == pytest.approx(180, abs=0.0001)
    assert not chain.transforms
    with pytest.raises(ValueError, match="explicit backbone hydrogens"):
        p.backbone_hbonds()


def test_surface_area_units_resolution_and_rigid_frames(chain: Trajectory) -> None:
    pytest.importorskip("mdtraj")
    p = chain.protein(whole=True)
    result = p.sasa(probe=0.14 * nm)
    assert len(result.totals) == len(result.residues) == 3
    for total, sites, refined in zip(
        result.totals, result.residues, result.refined, strict=True
    ):
        assert len(sites) == 3 and total.to(nm**2).value == pytest.approx(
            sum(a.value for a in sites)
        )
        assert 0 < total.value < 12 * 4 * math.pi * 0.31**2
        assert abs(total.value - refined.value) < 0.05
    assert max(a.value for a in result.totals) - min(a.value for a in result.totals) < 0.05
    assert p.sasa(probe=0.2 * nm).totals[0] > result.totals[0]
    with pytest.raises(ValueError):
        p.sasa(points=0)
    with pytest.raises(ValueError):
        p.sasa(probe=-0.14 * nm)


@pytest.mark.parametrize("metric", ["fold", "sasa", "rama", "secondary"])
def test_studio_dispatch_and_hashes(metric: str) -> None:
    pytest.importorskip("mdtraj")
    request = _request(metric, **({"probe_nm": 0.14} if metric == "sasa" else {}))
    report = analyze(request)
    assert report["frames"] == 3 and len(report["files_sha256"]) == 3
    assert report["provider"] == "MDTraj 1.11.2"
    assert len(report["labels"]) == (1 if metric == "rama" else 3)
    assert report["transforms"] == ("no_jump",)
    if metric == "fold":
        assert report["positions_nm"][0][1] == [0.3, 0.4, 0.3]
        assert report["links"][0] == (0, 1)
    with pytest.raises(ValueError, match="whole"):
        analyze(request | dict(whole=False))
    with pytest.raises(ValueError, match="explicit analysis settings"):
        analyze(request | dict(unknown=True))


def test_recorded_protein_tool_contract(tmp_path: Path) -> None:
    session = Session(tmp_path, None, True)
    reports = session.dispatch("analysis-protein-tools", {}) | session.dispatch(
        "analysis-fold", {}
    )
    original = session.dispatch("analysis-protein", {})
    assert set(reports) == {"fold", "sasa", "rama", "secondary", "backbone"}
    for kind, r in reports.items():
        assert kind == r["metric"]
        assert r["files_sha256"] == original["viewer"]["files_sha256"]
        assert r["times_ps"] == original["viewer"]["times_ps"]
        assert r["example"] == original["viewer"]["example"]
    fold = reports["fold"]
    assert fold["codes"] == reports["secondary"]["codes"]
    assert [fold["codes"][0].count(c) for c in "HEC"] == [18, 26, 32]
    alpha = [i for i, name in enumerate(fold["names"]) if name == "CA"]
    for frame, ref in zip(
        fold["positions_nm"], original["viewer"]["positions_nm"], strict=True
    ):
        for i, p in zip(alpha, ref, strict=True):
            assert frame[i] == pytest.approx(p, abs=0.000051)
    surface = reports["sasa"]
    assert surface["mean_nm2"] == pytest.approx(49.15352)
    assert surface["refined_nm2"][0] == pytest.approx(48.75889, abs=0.01)
    assert surface["total_nm2"] == pytest.approx([sum(row) for row in surface["area_nm2"]])
    rama = reports["rama"]
    assert len(rama["labels"]) == 74 and rama["labels"][0] == "A GLN2"
    assert rama["phi_deg"][0][0] == pytest.approx(-84.52931, abs=0.0001)
    assert rama["psi_deg"][0][0] == pytest.approx(137.84473, abs=0.0001)
    auto = reports["backbone"]
    assert len(auto["pairs"]) == 46 and sum(auto["counts"]) == 901
    for pair in auto["pairs"]:
        assert pair["present"] == [
            d < 0.35 and a > 150
            for d, a in zip(pair["distances_nm"], pair["angles_deg"], strict=True)
        ]
    manual = original["hbonds"]
    match = next(b for b in auto["pairs"] if b["atom_ids"] == manual["atom_ids"])
    assert match["present"] == manual["present"]
    assert match["distances_nm"] == pytest.approx(manual["values"])


def test_local_viewer_attribution_and_integrity() -> None:
    license_text = (ASSETS / "THIRD_PARTY.txt").read_text()
    js = gzip.decompress((ASSETS / "3Dmol.js.gz").read_bytes())
    assert hashlib.sha256(js).hexdigest() in license_text
    assert "University of Pittsburgh" in license_text
    assert b"3dmol v3.0.0" in js
    html = (ASSETS / "index.html").read_text()
    assert 'src="3Dmol.js"' in html
    assert 'src="https://' not in html


def test_displaced_oxygen_refused() -> None:
    pytest.importorskip("mdtraj")
    data = _request("fold")
    data["files"] = [base64.b64encode(b).decode() for b in _chain(displaced=True)]
    with pytest.raises(ValueError, match="bond lengths"):
        analyze(data)


def test_backbone_scan_agrees_with_assigned_triple(chain: Trajectory) -> None:
    pytest.importorskip("mdtraj")
    # Fold the synthetic trace so the first NH points directly at the third O.
    # Explicit H sites are inserted after each nitrogen in writer order.
    atoms = []
    bonds = []
    for i, atom in enumerate(chain.atoms):
        atoms.append(atom)
        if atom.name == "N":
            atoms.append(replace(atom, name="H", element="H", serial=100 + i))
            bonds.append((atom.serial, 100 + i))
    assert chain.site_data is not None
    data = replace(
        chain.site_data,
        atoms=tuple(atoms),
        bonds=chain.site_data.bonds + tuple(bonds),
        masses=tuple(chain.site_data.masses[0] for _ in atoms),
    )
    xy = [
        (0.5, 0.5),
        (0.6, 0.5),
        (0.44, 0.62),
        (0.45, 0.76),
        (0.34, 0.81),
        (0.55, 0.85),
        (0.53, 0.95),
        (0.68, 0.85),
        (0.80, 0.82),
        (0.85, 0.94),
        (0.90, 0.72),
        (0.99, 0.78),
        (1, 0.62),
        (0.92, 0.5),
        (0.80, 0.5),
    ]
    points = tuple((x * nm, y * nm, 0.5 * nm) for x, y in xy)
    path = replace(
        chain,
        atoms=tuple(atoms),
        site_data=data,
        frames=tuple(
            replace(f, positions=points, atoms=tuple(atoms), image_flags=None)
            for f in chain.frames
        ),
    )
    protein = path.protein(whole=True)
    found = protein.backbone_hbonds()
    assert len(found) == 1 and found[0].occupancy == 1
    assert found[0] == path.hbonds(
        donor=1, hydrogen=100, acceptor=12, max_distance=0.35 * nm, min_angle_degrees=150
    )
    assert not protein.backbone_hbonds(max_distance=0.3 * nm)
