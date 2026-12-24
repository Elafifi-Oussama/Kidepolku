"""One-water paths require simultaneous geometry, stable identities and a single image."""

from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import ComplexRun, K, kJ_per_mol, nm, ps
from kidepolku._complex_interactions import _Partner
from kidepolku._complex_water import _paths, _place, _pocket, _stage, _unions, _waters
from kidepolku.complex_md import ComplexSample
from kidepolku.studio._stability import stability
from kidepolku.trajectory import AtomIdentity


def sites() -> list[AtomIdentity]:
    return [
        AtomIdentity(1, "ND2", "N", "A", 1, "ASN"),
        AtomIdentity(2, "HD21", "H", "A", 1, "ASN"),
        AtomIdentity(4, "O", "O", "B", 1, "HOH"),
        AtomIdentity(5, "H1", "H", "B", 1, "HOH"),
        AtomIdentity(6, "H2", "H", "B", 1, "HOH"),
        AtomIdentity(7, "O", "O", "B", 2, "HOH"),
        AtomIdentity(8, "H1", "H", "B", 2, "HOH"),
        AtomIdentity(9, "H2", "H", "B", 2, "HOH"),
        AtomIdentity(11, "O1", "O", "D", 1, "LIG"),
    ]


def test_checked_water_topology() -> None:
    meta = dict(protein_sites=2, waters=2, ions={}, ligand_first_index=8)
    bonds = [(3, 2), (4, 2), (5, 6), (5, 7)]
    assert _waters(meta, sites(), bonds) == [(2, 3, 4), (5, 6, 7)]
    for invalid in [bonds[:-1], bonds + [(4, 5)], bonds + [(3, 2)], [(1, 2), *bonds[1:]]]:
        with pytest.raises(ValueError, match="connectivity"):
            _waters(meta, sites(), invalid)
    duplicate = sites()
    duplicate[5:8] = duplicate[2:5]
    with pytest.raises(ValueError, match="identity"):
        _waters(meta, duplicate, bonds)
    for count in (0, -1, 1, 3, True):
        with pytest.raises(ValueError, match="water|Water"):
            _waters(meta | dict(waters=count), sites(), bonds)


def test_swapped_water_across_changing_cell() -> None:
    np = pytest.importorskip("numpy")
    # Protein N–H → water O, then water O–H1 → ligand O. Exchange O4 and O7.
    cells = np.array([[3.0, 4, 5], [3.1, 4, 5], [3.2, 4, 5], [3.3, 4, 5]])
    angle = np.radians(104.52)
    water = 0.09572 * np.array([(0, 0, 0), (1, 0, 0), (np.cos(angle), np.sin(angle), 0)])
    xyz = np.zeros((4, 9, 3))
    xyz[:, 0, 0] = -0.28
    xyz[:, 1, 0] = -0.18
    xyz[:, 8, 0] = 0.31
    xyz[:, 2:5] = water + cells[:, None, :]
    xyz[:, 5:8] = water - cells[:, None, :]
    xyz[2:, 2:5, 1] += 0.8
    xyz[[0, 1, 3], 5:8, 1] += 0.8
    samples = [
        ComplexSample(
            i, i * 0.01 * ps, 300 * K, 0 * kJ_per_mol, 0 * nm, 0 * nm, 0.59 * nm, 0
        )
        for i in range(4)
    ]
    result = _stage(
        np,
        samples,
        xyz,
        cells,
        sites(),
        [(0, 1), (2, 3), (2, 4), (5, 6), (5, 7)],
        [(2, 3, 4), (5, 6, 7)],
        _Partner(heavy=[0], polar=[0], donors=[(0, 1)]),
        _Partner(heavy=[8], polar=[8]),
        8,
    )
    assert result["pocket_counts"] == result["bridging_water_counts"] == [1, 1, 1, 0]
    assert [r["frames"] for r in result["waters"]] == [[0, 1], [2]]
    assert [r["serials"] for r in result["bridges"]] == [[1, 4, 11], [1, 7, 11]]
    assert [r["occupancy"] for r in result["bridges"]] == [0.5, 0.25]
    (pair,) = result["connections"]
    assert pair["oxygen_serials_by_frame"] == [[4], [4], [7], []]
    assert pair["occupancy"] == 0.75 and pair["longest_samples"] == 3
    path = result["paths"][0]
    assert path["protein"]["serials"] == [1, 2, 4] and path["ligand"]["serials"] == [
        4,
        5,
        11,
    ]
    for leg, d in (("protein", 0.28), ("ligand", 0.31)):
        assert path[leg]["distance_nm"][:2] == pytest.approx([d, d])
        assert path[leg]["angle_deg"][:2] == pytest.approx([180.0, 180.0])
    assert result["view"]["points_nm"][0][2] == pytest.approx([0.0, 0.0, 0.0])


def test_no_mixing_legs_or_reusing_hydrogens() -> None:
    np = pytest.importorskip("numpy")
    xyz = np.zeros((9, 3))
    xyz[0, 0], xyz[1, 0], xyz[8, 0] = -0.28, -0.18, 0.58
    xyz[3, 1], xyz[4, 1] = 0.09, -0.09
    xyz[5, 0], xyz[6, 0], xyz[7, 0] = 0.28, 0.38, 0.20
    h = {2: (3, 4), 5: (6, 7)}
    p = _Partner(polar=[0], donors=[(0, 1)])
    lig = _Partner(polar=[8])
    # Each partner has a good geometry to a different water.
    assert not _paths(np, xyz, p, lig, [2, 5], h)
    # Both acceptors line up with the very same water hydrogen.
    xyz[0], xyz[8] = [0, 0.25, 0], [0, 0.32, 0]
    assert not _paths(np, xyz, _Partner(polar=[0]), lig, [2], h)
    xyz[8] = [0, -0.32, 0]
    assert _paths(np, xyz, _Partner(polar=[0]), lig, [2], h) == [(2, (2, 3, 0), (2, 4, 8))]
    xyz[8] = [0, -0.35, 0]
    assert not _paths(np, xyz, _Partner(polar=[0]), lig, [2], h)


def test_union_across_hydrogens_and_simultaneous_waters() -> None:
    bridges, pairs = _unions(
        {
            (2, (0, 1, 2), (2, 3, 8)): [0, 2],
            (2, (0, 1, 2), (2, 4, 8)): [1, 2],
            (5, (0, 1, 5), (5, 6, 8)): [2],
        },
        sites(),
        4,
    )
    assert [r["frames"] for r in bridges] == [[0, 1, 2], [2]]
    assert pairs[0]["oxygen_serials_by_frame"] == [[4], [4], [4, 7], []]
    assert pairs[0]["occupancy"] == 0.75


def test_distance_and_image_guards() -> None:
    np = pytest.importorskip("numpy")
    frame = np.zeros((6, 3))
    frame[0, 0] = 0.4
    frame[1, 0] = -0.4
    assert _pocket(np, frame, np.array([2]), [0], [1]) == [2]
    frame[0, 0] = 0.400001
    assert _pocket(np, frame, np.array([2]), [0], [1]) == []
    with pytest.raises(ValueError, match="Broken TIP3P"):
        _place(np, frame, np.array([3, 3, 3]), np.array([[2, 3, 4]]), [1])
    frame[5, 0] = 2
    with pytest.raises(ValueError, match="unambiguous"):
        _place(np, frame, np.array([3, 3, 3]), np.array([[2, 3, 4]]), [1, 5])


def test_session_and_evidence(tmp_path: Path) -> None:
    run = ComplexRun(tmp_path, (), {})
    with pytest.raises(ValueError, match="Missing"):
        run.water_bridges()
    with patch.object(ComplexRun, "water_bridges", return_value={"stages": []}) as analyze:
        for bad in (dict(key="x", path="file"), dict(key=str(tmp_path)), dict()):
            with pytest.raises(ValueError):
                stability(dict(action="water-bridges", **bad), tmp_path, {"x": run})
        analyze.assert_not_called()
        assert stability(dict(action="water-bridges", key="x"), tmp_path, {"x": run}) == {
            "stages": []
        }


def test_startup_has_nearby_water_without_a_bridge(tmp_path: Path) -> None:
    report = stability(dict(action="water-startup"), tmp_path, {})
    direct = stability(dict(action="interaction-example"), tmp_path, {})
    assert report["source_sha256"] == direct["source_sha256"]
    assert report["sha256"] == direct["sha256"]
    assert report["water_count"] == 6185
    (stage,) = report["stages"]
    assert stage["frames"] == 21
    assert stage["pocket_counts"] == [0] * 16 + [1] * 4 + [2]
    assert stage["bridging_water_counts"] == [0] * 21
    assert stage["paths"] == stage["bridges"] == stage["connections"] == []
    assert [(r["oxygen"], r["frames"]) for r in stage["waters"]] == [
        (18593, [16, 17, 18, 19, 20]),
        (19784, [20]),
    ]
    with pytest.raises(ValueError, match="session"):
        stability(dict(action="water-startup", path="test"), tmp_path, {})


def test_conditioning_geometry_and_identity(tmp_path: Path) -> None:
    import math

    r = stability(dict(action="water-example"), tmp_path, {})
    startup = stability(dict(action="water-startup"), tmp_path, {})
    assert r["parent_sha256"] == startup["source_sha256"]
    assert (
        r["sha256"]["trajectory.dcd"]
        == "42b1c0ad3fd491733b6d00999d631850c4dae7575b9e2e7b74060a63a1c3fbf6"
    )
    nvt, s = r["stages"]
    assert nvt["ensemble"] == "NVT" and nvt["frames"] == 21 and not nvt["bridges"]
    assert s["ensemble"] == "NPT" and s["frames"] == 100
    assert len(nvt["waters"]) == 5 and len(s["waters"]) == 13
    assert sum(s["pocket_counts"]) == 461 and sum(s["bridging_water_counts"]) == 22
    water = next(a for a in s["waters"] if a["oxygen"] == 14744)
    (link,) = s["bridges"]
    (pair,) = s["connections"]
    (path,) = s["paths"]
    assert len(water["frames"]) == 79
    assert link["serials"] == [1724, 14744, 20734] and link["residue"] == "A:ASP103"
    assert link["frames"] == pair["frames"] == path["frames"] == water["bridge_frames"]
    assert link["occupancy"] == 0.22 and link["longest_samples"] == 7
    assert path["protein"]["serials"] == [14744, 14745, 1724]
    assert path["ligand"]["serials"] == [14744, 14746, 20734]
    assert s["times_ps"][14] == 0.875
    assert path["ligand"]["angle_deg"][14] == pytest.approx(154.22276, abs=1e-4)
    assert 13 not in link["frames"] and 14 in link["frames"]
    order = {a["serial"]: i for i, a in enumerate(s["view"]["atoms"])}
    for k, frame in enumerate(s["view"]["points_nm"]):
        matches = []
        for side in ("protein", "ligand"):
            leg = path[side]
            d, h, a = [frame[order[j]] for j in leg["serials"]]
            da, dh, ah = math.dist(d, a), math.dist(d, h), math.dist(a, h)
            angle = math.degrees(math.acos((dh**2 + ah**2 - da**2) / (2 * dh * ah)))
            assert da == pytest.approx(leg["distance_nm"][k], abs=2e-6)
            assert angle == pytest.approx(leg["angle_deg"][k], abs=0.002)
            matches.append(0.20 <= da < 0.35 and angle > 150)
        assert all(matches) == (k in link["frames"])
