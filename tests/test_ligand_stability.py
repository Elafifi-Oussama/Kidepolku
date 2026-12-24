"""Known-answer pose changes, replica checks and local Studio routing."""

import math
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import ComplexRun, compare_ligand_stability
from kidepolku.complex_md import Data
from kidepolku.ligand_stability import _compare_phase, _fit, _metrics
from kidepolku.replicas import _fingerprint
from kidepolku.studio._stability import stability


@pytest.mark.parametrize("degrees", [0, 30, 90, 180])
def test_pose_motion_after_protein_fit(degrees: int) -> None:
    np = pytest.importorskip("numpy")
    ca = np.array([[0, 1, 1], [0, 2, 1], [1, 1, 1], [1, 1, 3]], float)
    # A rectangle with RMS radius 0.5 nm, rotated about its normal.
    ligand = np.array([[0.3, 0.4, 0], [0.3, -0.4, 0], [-0.3, -0.4, 0], [-0.3, 0.4, 0]])
    ref = np.vstack((ca, ligand))
    phi = math.radians(degrees)
    c, s = math.cos(phi), math.sin(phi)
    rotation = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    new = np.vstack((ca, ligand @ rotation + [0.03, 0, 0.04]))
    # Add an unrelated rotation and translation to the entire complex.
    raw = new @ np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]]) + [4, -2, 7]
    before = raw.copy()
    fit = _fit(np, raw, ref, [0, 1, 2, 3])
    assert np.allclose(fit, new, atol=1e-12, rtol=0) and np.array_equal(before, raw)
    result = _metrics(np, fit[4:], ligand)
    assert result["pose_rmsd"] == pytest.approx(
        math.hypot(math.sin(phi / 2), 0.05), abs=1e-12
    )
    assert result["centroid_shift"] == pytest.approx(0.05, abs=1e-12)
    assert result["rotation"] == pytest.approx(degrees, abs=1e-10)
    assert result["shape_rmsd"] == pytest.approx(0, abs=1e-12)


def test_pure_shape_and_mirror() -> None:
    np = pytest.importorskip("numpy")
    x = np.array(
        [[1.0, 0, 0], [-1.0, 0, 0], [0, 2.0, 0], [0, -2.0, 0], [0, 0, 3.0], [0, 0, -3.0]]
    )
    assert set(_metrics(np, x, x).values()) == {0.0}
    stretched = _metrics(np, x * 1.1, x)
    assert stretched["pose_rmsd"] == pytest.approx(math.sqrt(14 / 3) * 0.1)
    assert stretched["shape_rmsd"] == pytest.approx(stretched["pose_rmsd"])
    assert stretched["centroid_shift"] == 0 and stretched["rotation"] == 0
    assert _metrics(np, x * [-1, 1, 1], x)["shape_rmsd"] > 0.1


def test_degenerate_orientation_is_not_guessed() -> None:
    np = pytest.importorskip("numpy")
    line = np.arange(12).reshape(4, 3)
    with pytest.raises(ValueError, match="Protein"):
        _fit(np, line, line, [0, 1, 2, 3])
    with pytest.raises(ValueError, match="collinear"):
        _metrics(np, line, line)
    with pytest.raises(ValueError, match="three"):
        _metrics(np, line[:2], line[:2])
    symmetric = np.vstack((np.eye(3), -np.eye(3)))
    with pytest.raises(ValueError, match="ambiguous"):
        _metrics(np, symmetric * [-1, 1, 1], symmetric)


def _phase(value: float) -> Data:
    return dict(
        ensemble="NPT",
        frames=[dict(step=25, time_ps=0.025), dict(step=50, time_ps=0.05)],
        means=dict(pose_rmsd=value, centroid_shift=0.01, rotation=15, shape_rmsd=0.01),
    )


def test_equal_replica_weights_and_phase_guard() -> None:
    stages = (_phase(0.1), _phase(0.2), _phase(0.3))
    stats = _compare_phase(stages)["metrics"]
    assert stats["pose_rmsd"]["mean"] == pytest.approx(0.2)
    assert stats["pose_rmsd"]["sem"] == pytest.approx(0.1 / math.sqrt(3))
    assert stats["pose_rmsd"]["interval95"][1] == pytest.approx(
        0.2 + 4.30265273 * 0.1 / math.sqrt(3)
    )
    assert stats["rotation"]["unit"] == "deg" and stats["rotation"]["interval95"] is None
    stages[1]["ensemble"] = "NVT"
    with pytest.raises(ValueError, match="phases"):
        _compare_phase(stages)
    stages[1]["ensemble"] = "NPT"
    stages[1]["frames"][0]["time_ps"] = 0.05
    with pytest.raises(ValueError, match="times"):
        _compare_phase(stages)


def test_studio_one_or_more_runs_and_restrictions(tmp_path: Path) -> None:
    run = ComplexRun(tmp_path, (), {})
    cache = {"a": run, "b": run}
    request = dict(action="ligand-stability", keys=["a"])
    with patch.object(ComplexRun, "ligand_stability", return_value={"seed": 42}):
        assert stability(request, tmp_path, cache) == dict(
            runs=[dict(seed=42)], comparisons=[]
        )
        bad: Data
        for bad in (
            dict(keys=[]),
            dict(keys=["a", "a"]),
            dict(keys=["path"]),
            dict(directory="db"),
        ):
            with pytest.raises(ValueError):
                stability(request | bad, tmp_path, cache)
    with patch(
        "kidepolku.studio._stability.compare_ligand_stability", return_value={}
    ) as compare:
        stability(dict(request, keys=["a", "b"]), tmp_path, cache)
        compare.assert_called_once_with(run, run)
    with pytest.raises(ValueError, match="at least two"):
        compare_ligand_stability(run)
    run.provenance["extension"] = {"block": 1}
    with pytest.raises(ValueError, match="extension"):
        run.ligand_stability()
    with pytest.raises(ValueError, match="extensions"):
        stability(request, tmp_path, cache)


def test_recorded_ligand_motion(tmp_path: Path) -> None:
    data = stability(dict(action="ligand-example"), tmp_path, {})
    assert data["protocol_sha256"] == _fingerprint(data["protocol"])
    assert [r["seed"] for r in data["runs"]] == [42, 142, 242]
    assert [s["frames"] for s in data["comparisons"]] == [11, 40]
    stats = data["comparisons"][1]["metrics"]
    assert stats["pose_rmsd"]["mean"] == pytest.approx(0.0634829643)
    assert stats["centroid_shift"]["sem"] == pytest.approx(0.0057918507)
    assert stats["rotation"]["mean"] == pytest.approx(5.66524308)
    assert stats["shape_rmsd"]["mean"] == pytest.approx(0.0426740452)
    for r, entry in zip(data["runs"], data["replicas"], strict=True):
        assert r["source_sha256"] == entry["source_sha256"]
        assert r["max_saved_rmsd_difference_nm"] < 1e-7
        assert len(r["ca_serials"]) == 127
        view = r["view"]
        ligand = [i for i, a in enumerate(view["atoms"]) if a["ligand"]]
        assert len(ligand) == 31
        assert [view["atoms"][i]["serial"] for i in ligand] == r["ligand_serials"]
        nvt, npt = r["stages"]
        assert not any(nvt["frames"][0]["values"].values())
        assert npt["frames"][0]["values"]["pose_rmsd"] > 0
        for phase in (nvt, npt):
            for f in phase["frames"]:
                squares = [
                    math.dist(f["points_nm"][i], view["reference_nm"][i]) ** 2
                    for i in ligand
                ]
                displayed = math.sqrt(sum(squares) / len(ligand))
                assert displayed == pytest.approx(f["values"]["pose_rmsd"], abs=2e-5)
