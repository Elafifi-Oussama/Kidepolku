"""Phase isolation, diagnostics and geometric controls for complex equilibration."""

import random
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import ComplexRun, K, bar, nm, ps
from kidepolku._complex_stability import _hydrogens, _occupancy, _screen
from kidepolku.studio._stability import keep_complex, stability


def test_short_and_drifting_windows() -> None:
    brief = _screen([180 * K, 200 * K, 220 * K, 210 * K], 0.01 * ps, 300)
    assert brief["mean"] == 202.5 and brief["target_difference"] == -97.5
    assert brief["sem"] is None and brief["drift"] is None
    assert "Too short" in brief["warnings"][0]
    drift = _screen([(i + 100) * K for i in range(180)], 0.01 * ps)
    assert drift["drift"] and drift["sem"] is None
    assert _screen([300 * K] * 101, 0.01 * ps)["sem"] is None
    rng = random.Random(3)
    stable = _screen([(300 + rng.gauss(0, 1)) * K for _ in range(180)], 0.1 * ps, 300)
    assert stable["sem"] > 0 and not stable["warnings"]
    assert stable["diagnostics"]["discarded_samples"] == 0


def test_geometric_hits_and_runs() -> None:
    np = pytest.importorskip("numpy")
    xyz = np.array(
        [(0, 0, 0), (0.1, 0, 0), (0.3, 0, 0), (0.35, 0, 0), (0.1, 0.2, 0), (0.199, 0, 0)]
    )
    assert _hydrogens(np, xyz, [(0, 1)], [2, 3, 4, 5]) == [(0, 1, 2)]
    assert not _hydrogens(np, xyz, [], [2])
    xyz[2] = xyz[1] = (0.25, 0, 0)
    with pytest.raises(ValueError, match="Degenerate"):
        _hydrogens(np, xyz, [(0, 1)], [2])
    result = _occupancy({(5, 2): [0, 2, 3, 4, 6]}, {5: "A", 2: "B"}, 8)[0]
    assert result["occupancy"] == 5 / 8 and result["longest_samples"] == 3


@pytest.mark.parametrize(
    ("nvt", "npt", "stride"),
    [
        (0, 50, 5),
        (100, 10, 5),
        (5, 30, 0),
        (11, 50, 10),
        (10, 1000, 1),
        (10000, 11000, 500),
    ],
)
def test_bad_intervals(tmp_path: Path, nvt: int, npt: int, stride: int) -> None:
    run = ComplexRun(tmp_path, (), {})
    with pytest.raises(ValueError, match="steps"):
        run.equilibrate(seed=8, nvt_steps=nvt, npt_steps=npt, every=stride, reviewed=True)


def test_refuse_unreviewed_or_incompatible_run(tmp_path: Path) -> None:
    run = ComplexRun(tmp_path, (), {})
    with pytest.raises(ValueError, match="Review"):
        run.equilibrate(seed=8)
    with pytest.raises(ValueError, match="seed"):
        run.equilibrate(seed=True, reviewed=True)
    with pytest.raises(ValueError):
        run.equilibrate(seed=4, pressure=1 * nm, reviewed=True)
    with pytest.raises(ValueError, match="target"):
        run.equilibrate(seed=8, pressure=-1 * bar, reviewed=True)
    with pytest.raises(ValueError, match="Missing"):
        run.stability()


def test_session_handles_only(tmp_path: Path) -> None:
    runs: dict[str, ComplexRun] = {}
    run = ComplexRun(
        tmp_path, (), dict(sha256={"final.xml.gz": "digest"}, review=dict(pose=1))
    )
    key = keep_complex(runs, run)
    assert stability(dict(action="list"), tmp_path, runs)["runs"][0]["key"] == key
    with pytest.raises(ValueError, match="session"):
        stability(dict(action="analyze", key=str(tmp_path)), tmp_path, runs)
    request = dict(key=key, action="review")
    with patch.object(ComplexRun, "equilibrate", return_value=run) as provider:
        info = stability(request, tmp_path, runs)
        assert info["plan"]["pressure_bar"] == 1
        for changes in ({"review_id": "old"}, {"reviewed": 1}, {"directory": "elsewhere"}):
            body = dict(key=key, action="run", reviewed=True, review_id=info["review_id"])
            with pytest.raises(ValueError, match="confirm"):
                stability(body | changes, tmp_path, runs)
        provider.assert_not_called()
        stability(body, tmp_path, runs)
        assert provider.call_args.kwargs["pressure"] == 1 * bar
        assert provider.call_args.kwargs["npt_steps"] == 2500


def test_recorded_stages_and_startup_chain(tmp_path: Path) -> None:
    data = stability({"action": "example"}, tmp_path, {})
    original = data["startup"]
    (startup,) = original["report"]["stages"]
    assert not startup["pressure_available"] and "pressure" not in startup["metrics"]
    result = data["example"]
    meta = result["record"]["equilibration"]
    assert meta["parent_sha256"] == original["report"]["source_sha256"]
    assert meta["parent_state_sha256"] == original["record"]["sha256"]["final.xml.gz"]
    fixed, controlled = result["report"]["stages"]
    assert fixed["ensemble"] == "NVT" and controlled["ensemble"] == "NPT"
    assert (fixed["frames"], controlled["frames"]) == (21, 100)
    assert fixed["times_ps"][-1] == 0.5
    assert controlled["times_ps"][0] == pytest.approx(0.525)
    assert fixed["metrics"]["pressure"]["target"] is None
    assert fixed["metrics"]["temperature"]["values"][0] == pytest.approx(
        startup["metrics"]["temperature"]["values"][-1], rel=1e-5
    )
    pressure = controlled["metrics"]["pressure"]
    assert pressure["target"] == 1 and pressure["unit"] == "bar"
    assert pressure["mean"] == pytest.approx(-420.176472)
    assert pressure["drift"] and pressure["sem"] is None
    assert len(controlled["rmsf"]) == 127
    assert controlled["rmsf"][0]["serial"] == 5
    assert sum(r["occupancy"] == 1 for r in controlled["contacts"]) == 7
    assert controlled["hydrogen_geometry"][0]["occupancy"] == 0.73
