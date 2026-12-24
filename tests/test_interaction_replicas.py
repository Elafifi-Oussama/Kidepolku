"""Cross-run interaction statistics, evidence checks and session boundaries."""

import gzip
import json
import math
from pathlib import Path
from unittest.mock import Mock, create_autospec, patch

import pytest

from kidepolku import ComplexRun, compare_interactions
from kidepolku._complex_interactions import _residue_totals
from kidepolku.complex_md import Data
from kidepolku.docking import DockingResult
from kidepolku.interaction_replicas import (
    _check_members,
    _events,
    _member,
    _native,
    _phase,
    _rows,
)
from kidepolku.replicas import _fingerprint
from kidepolku.studio._docking import complex_dynamics
from kidepolku.studio._stability import stability


def _stage(frames: list[int], extra: list[int] | None = None) -> Data:
    sites = []
    for i, hits in enumerate((frames, extra)):
        if hits:
            sites.append(
                dict(
                    residue="A:ASP1",
                    serials=[1, 21 + i],
                    sites=["OD2", f"O{i}"],
                    frames=hits,
                )
            )
    return dict(
        ensemble="NPT",
        frames=4,
        steps=[25, 50, 75, 100],
        times_ps=[0.025, 0.050, 0.075, 0.1],
        pairs=dict(contact=sites),
        residues=dict(contact=_residue_totals(sites, 4)),
    )


def test_one_fraction_per_run_and_zero_for_absent_sites() -> None:
    p = _phase((_stage([1], [1, 2]), _stage([]), _stage([0, 1, 2, 3])))
    c = p["classes"]["contact"]
    row = c["residues"][0]
    assert row["frames"] == [[1, 2], [], [0, 1, 2, 3]]
    assert row["occupancies"] == [0.5, 0, 1]
    assert row["replicas_with_hits"] == 2
    assert row["mean"] == 0.5 and row["sem"] == pytest.approx(0.5 / math.sqrt(3))
    # df=2, two-sided Student 95%. Bounds must remain visible outside [0,1].
    delta = 4.302652729696142 * 0.5 / math.sqrt(3)
    assert row["interval95"] == pytest.approx([0.5 - delta, 0.5 + delta])
    assert c["overall"]["mean"] == 0.5
    assert c["sites"][0]["frames"] == [[1], [], [0, 1, 2, 3]]
    assert c["sites"][1]["occupancies"] == [0.5, 0, 0]


def test_constant_fraction_does_not_imply_exact_precision() -> None:
    row = _phase((_stage([0]), _stage([1])))["classes"]["contact"]["overall"]
    assert row["mean"] == 0.25 and row["sem"] == 0 and row["interval95"] is None
    empty = _phase((_stage([]), _stage([])))["classes"]["contact"]
    assert not empty["residues"] and empty["overall"]["interval95"] is None


def test_clocks_and_site_identity_must_match() -> None:
    a, b = _stage([0]), _stage([0])
    with pytest.raises(ValueError, match="clocks"):
        _phase((a, dict(b, ensemble="NVT")))
    with pytest.raises(ValueError, match="clocks"):
        _phase((a, dict(b, times_ps=[0, 0.025, 0.05, 0.075])))
    b["pairs"]["contact"][0]["sites"][0] = "OD1"
    with pytest.raises(ValueError, match="identity"):
        _phase((a, b))
    with pytest.raises(ValueError, match="identity"):
        _rows([a["pairs"]["contact"] * 2], 4)


def test_compare_endpoint_union_not_water_serial() -> None:
    reports = []
    for oxygen, hits in [(11, [1, 2]), (14, [0]), (11, [])]:
        run = Mock()
        direct = _stage([])
        direct["view"] = {}
        connection = dict(
            residue="A:ASP1",
            sites=["OD2", "O1"],
            serials=[1, 21],
            frames=hits,
            oxygen_serials_by_frame=[[oxygen] if k in hits else [] for k in range(4)],
        )
        wet = dict(direct, connections=[connection] if hits else [])
        run.interactions.return_value = dict(
            stages=[direct], source_sha256="hash", rules={}
        )
        run.water_bridges.return_value = dict(
            stages=[wet], source_sha256="hash", rules=dict(bridge="rule")
        )
        reports.append(_events(run, dict(source_sha256="hash"))["stages"][0])
    sites = _phase(tuple(reports))["classes"]["water_bridge"]["sites"]
    assert len(sites) == 1
    assert sites[0]["serials"] == [1, 21] and sites[0]["mean"] == 0.25
    assert sites[0]["frames"] == [[1, 2], [0], []]


def _entry(seed: int) -> Data:
    files = {
        f: f"{seed}-{f}"
        for f in ("trajectory.dcd", "samples.csv", "initial.xml.gz", "final.xml.gz")
    }
    return dict(
        seed=seed, streams=[seed, seed + 1, seed + 2], files=files, startup_files=files
    )


@pytest.mark.parametrize("seed", [42, 43, 44])
def test_overlapping_streams(seed: int) -> None:
    with pytest.raises(ValueError, match="overlapping"):
        _check_members([({}, _entry(42)), ({}, _entry(seed))])


@pytest.mark.parametrize(
    "key", ["pose", "target_bar", "steps", "every", "solute_sha256", "native_sha256"]
)
def test_protocol_change(key: str) -> None:
    with pytest.raises(ValueError, match="protocol"):
        _check_members([({key: 1}, _entry(42)), ({key: 2}, _entry(142))])


@pytest.mark.parametrize(
    "key", ["trajectory.dcd", "samples.csv", "initial.xml.gz", "final.xml.gz"]
)
def test_copied_native_evidence(key: str) -> None:
    entry = _entry(242)
    entry["files"][key] = _entry(42)["files"][key]
    with pytest.raises(ValueError, match="Duplicate"):
        _check_members([({}, _entry(42)), ({}, entry)])


def test_verify_seed_and_preserve_force_settings(tmp_path: Path) -> None:
    run = ComplexRun(tmp_path, (), {})
    name = "integrator.xml.gz"

    def digest(seed: int, temp: int) -> str:
        xml = f'<Integrator randomSeed="{seed}" temperature="{temp}"/>'
        (tmp_path / name).write_bytes(gzip.compress(xml.encode()))
        return _native(run, name, seed)

    assert digest(43, 300) == digest(143, 300) != digest(43, 301)
    with pytest.raises(ValueError, match="seed"):
        _native(run, name, 143)


def test_require_independent_startups(tmp_path: Path) -> None:
    run = ComplexRun(tmp_path, (), dict(equilibration={"parent_sha256": "missing"}))
    with pytest.raises(ValueError, match="at least two"):
        compare_interactions(run)
    with pytest.raises(ValueError, match="one original"):
        compare_interactions(run, run, startups=[run])
    with pytest.raises(ValueError, match="matching startups"):
        _member(run, None)
    with pytest.raises(ValueError, match="original startup"):
        _member(run, run)
    run.provenance["extension"] = {"block": 1}
    with pytest.raises(ValueError, match="extensions"):
        _member(run, None)


def test_session_handles_only(tmp_path: Path) -> None:
    item = ComplexRun(tmp_path, (), {})
    runs = {"a": item, "b": item}
    req = dict(action="compare-interactions", keys=["a", "b"])
    with patch(
        "kidepolku.studio._stability.compare_interactions", return_value={}
    ) as compare:
        for bad in (
            dict(keys=["a"]),
            dict(keys=["a", "a"]),
            dict(keys=["a", "path"]),
            dict(keys="ab"),
            dict(directory="db"),
        ):
            with pytest.raises(ValueError):
                stability(req | bad, tmp_path, runs)
        compare.assert_not_called()
        stability(req, tmp_path, runs)
        compare.assert_called_once_with(item, item)
        item.provenance["equilibration"] = dict(parent_sha256="unknown")
        with pytest.raises(ValueError, match="Parent startup"):
            stability(req, tmp_path, runs)


def test_seed_changes_require_a_new_review(tmp_path: Path) -> None:
    dock = create_autospec(DockingResult, instance=True)
    dock.dynamics.return_value.review = {"pose": 1}
    request = dict(action="review", key="a", pose=1, seed=142)
    cache: dict[str, DockingResult] = {"a": dock}
    out = complex_dynamics(request, tmp_path, cache)
    assert out["seed"] == 142
    with pytest.raises(ValueError, match="Recheck"):
        complex_dynamics(
            dict(
                request, action="run", reviewed=True, seed=242, review_id=out["review_id"]
            ),
            tmp_path,
            cache,
        )
    dock.dynamics.return_value.run.assert_not_called()
    with pytest.raises(ValueError, match="seed"):
        complex_dynamics(dict(request, seed=True), tmp_path, cache)
    run = ComplexRun(
        tmp_path,
        (),
        dict(
            ion_seed=142,
            thermostat_seed=143,
            velocity_seed=144,
            sha256={"final.xml.gz": "digest"},
        ),
    )
    runs = {"a": run}
    req = dict(action="review", key="a", seed=184)
    plan = stability(req, tmp_path, runs)
    assert plan["plan"]["seed"] == 184
    with pytest.raises(ValueError, match="confirm"):
        stability(
            dict(req, action="run", seed=284, reviewed=True, review_id=plan["review_id"]),
            tmp_path,
            runs,
        )
    with pytest.raises(ValueError, match="fresh"):
        stability(dict(req, seed=141), tmp_path, runs)


def test_recorded_independent_openmm_runs(tmp_path: Path) -> None:
    report = stability({"action": "replica-example"}, tmp_path, {})
    assert report["protocol_sha256"] == _fingerprint(report["protocol"])
    assert [r["seed"] for r in report["replicas"]] == [42, 142, 242]
    assert len({r["files"]["trajectory.dcd"] for r in report["replicas"]}) == 3
    assert len({r["startup_sha256"] for r in report["replicas"]}) == 3
    nvt, npt = report["stages"]
    assert nvt["ensemble"] == "NVT" and nvt["frames"] == 11
    assert npt["ensemble"] == "NPT" and npt["frames"] == 40
    assert npt["steps"] == list(range(275, 1251, 25))
    assert nvt["classes"]["water_bridge"]["sites"] == []
    contact = npt["classes"]["hydrogen"]["residues"][0]
    assert contact["residue"] == "A:ASN99"
    assert [len(hit) for hit in contact["frames"]] == [30, 38, 38]
    assert contact["mean"] == pytest.approx(106 / 120) and contact["sem"] == pytest.approx(
        1 / 15
    )
    bridge = npt["classes"]["water_bridge"]["sites"][0]
    assert bridge["frames"] == [[22], [], []] and bridge["serials"] == [1724, 20734]
    assert bridge["occupancies"] == [0.025, 0, 0]
    assert bridge["mean"] == pytest.approx(1 / 120)
    assert bridge["sem"] == pytest.approx(1 / 120)
    assert json.loads(json.dumps(report, allow_nan=False)) == report
