"""Cross-tool contracts for verified pocket windows and matching replicas."""

import json
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import ComplexRun, compare_pocket_dynamics
from kidepolku.complex_md import Data
from kidepolku.pocket_dynamics import _combine, _compare, _measure
from kidepolku.replicas import _fingerprint
from kidepolku.studio._stability import stability


def _example() -> Data:
    np = pytest.importorskip("numpy")
    atoms = [
        dict(residue="A:GLY1", name="CA", serial=1, ligand=False),
        dict(residue="A:GLY2", name="CA", serial=2, ligand=False),
        dict(residue="B:LIG1", name="N", serial=3, ligand=True),
    ]
    frames = [
        dict(step=i, time_ps=i * 0.1, points_nm=np.array([[0, 0, 0], [1, 0, 0], [x, 0, 0]]))
        for i, x in enumerate((0.4, 0.400001, 0.8, 0.3))
    ]
    return dict(
        view=dict(atoms=atoms, residues=["A:GLY1", "A:GLY2"]),
        stages=[
            dict(ensemble="NVT", frames=frames[:2]),
            dict(ensemble="NPT", frames=frames[2:]),
        ],
    )


def test_metrics_precede_rounding_and_keep_reference() -> None:
    report = _measure(_example(), 42)
    nvt, npt = report["stages"]
    assert nvt["frames"][0]["points_nm"] == nvt["frames"][1]["points_nm"]
    assert nvt["metrics"]["contact_retention"][0]["series"] == (1, 0)
    assert npt["metrics"]["contact_retention"][0]["series"] == (0, 1)
    assert npt["metrics"]["contact_retention"][1]["value"] is None
    assert npt["metrics"]["contact_streak"][0]["series"] == (0, 1)
    assert npt["metrics"]["correlation"][0]["value"] is None
    assert npt["metrics"]["sidechain_rmsf"][0]["value"] is None
    json.dumps(report, allow_nan=False)
    with pytest.raises(ValueError, match="times"):
        _compare((nvt, dict(npt, ensemble="NVT")))
    with pytest.raises(ValueError, match="phases"):
        _compare((nvt, npt))


def test_incomplete_windows_and_bad_sites() -> None:
    data = _example()
    data["stages"][0]["frames"].pop()
    with pytest.raises(ValueError, match="at least two"):
        _measure(data, 42)
    data = _example()
    data["view"]["atoms"][1]["residue"] = "A:GLY1"
    with pytest.raises(ValueError, match="Duplicate atom"):
        _measure(data, 42)
    data = _example()
    data["view"]["atoms"][0]["name"] = "C"
    with pytest.raises(ValueError, match="Cα"):
        _measure(data, 42)


def test_matching_and_missing_runs() -> None:
    a = dict(sites=("A:GLY1",), value=0.1)
    b = dict(a, value=0.3)
    result = _combine((a, b))
    assert result["mean"] == pytest.approx(0.2)
    assert result["sem"] == pytest.approx(0.1)
    assert result["interval95"][1] == pytest.approx(0.2 + 0.1 * 12.7062047)
    assert _combine((a, a))["interval95"] is None
    missing = _combine((a, b, dict(b, value=None)))
    assert missing["mean"] is missing["sem"] is missing["interval95"] is None
    assert missing["values"] == [0.1, 0.3, None] and missing["note"]
    with pytest.raises(ValueError, match="identical sites"):
        _combine((a, dict(b, sites=("A:GLY2",))))


def test_studio_pocket_requests(tmp_path: Path) -> None:
    run = ComplexRun(tmp_path, (), {})
    cache = {"first": run, "second": run}
    single = dict(action="pocket-dynamics", keys=["first"])
    with patch.object(ComplexRun, "pocket_dynamics", return_value={"seed": 42}):
        result = stability(single, tmp_path, cache)
        assert result == dict(runs=[dict(seed=42)], comparisons=[])
        for keys in ([], ["first", "first"], ["absent"]):
            with pytest.raises(ValueError):
                stability(dict(single, keys=keys), tmp_path, cache)
    with patch(
        "kidepolku.studio._stability.compare_pocket_dynamics", return_value={}
    ) as compare:
        stability(dict(single, keys=list(cache)), tmp_path, cache)
        compare.assert_called_once_with(run, run)
    with pytest.raises(ValueError, match="at least two"):
        compare_pocket_dynamics(run)
    run.provenance["extension"] = {"block": 1}
    with pytest.raises(ValueError, match="extension"):
        run.pocket_dynamics()
    with pytest.raises(ValueError, match="extensions"):
        stability(single, tmp_path, cache)


def test_recorded_pocket_control(tmp_path: Path) -> None:
    data = stability(dict(action="pocket-example"), tmp_path, {})
    assert data["protocol_sha256"] == _fingerprint(data["protocol"])
    assert [r["seed"] for r in data["runs"]] == [42, 142, 242]
    assert [c["ensemble"] for c in data["comparisons"]] == ["NVT", "NPT"]
    npt = data["comparisons"][1]["metrics"]
    assert npt["ca_rmsf"][0]["sites"] == ["A:ASN99"]
    assert npt["ca_rmsf"][0]["mean"] == pytest.approx(0.0278044623)
    assert npt["sidechain_rmsf"][0]["sem"] == pytest.approx(0.0024860459)
    assert npt["chi1_shift"][0]["mean"] == pytest.approx(9.59410482)
    assert npt["contact_retention"][0]["mean"] == 0.96875
    assert npt["contact_streak"][0]["interval95"] is None
    assert npt["correlation"][0]["mean"] == pytest.approx(-0.436788894)
    for r, entry in zip(data["runs"], data["replicas"], strict=True):
        assert r["selection_seed"] == 42
        assert r["source_sha256"] == entry["source_sha256"]
        assert len(r["tools"]) == 10 and len(r["view"]["residues"]) == 6
        assert r["view"]["atoms"] == data["runs"][0]["view"]["atoms"]
        for p, count in zip(r["stages"], (11, 40), strict=True):
            assert len(p["frames"]) == count
            assert set(p["metrics"]) == set(r["tools"])
            assert len(p["metrics"]["pair_distance_sd"]) == 15
            for key, rows in p["metrics"].items():
                assert all(
                    len(row["series"]) == (0 if key == "correlation" else count)
                    for row in rows
                )
