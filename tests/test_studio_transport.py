"""Known-answer and refusal cases for structural and transport curves in Studio."""

import base64
import hashlib
import json
import math
import random
import statistics
from dataclasses import replace
from pathlib import Path

import pytest

from kidepolku import nm, ps
from kidepolku.studio._analysis import _dump, analyze
from kidepolku.studio._science import Data
from kidepolku.studio._server import Session


def encode(raw: bytes) -> str:
    return base64.b64encode(raw).decode()


def dump(positions: list[list[tuple[float, ...]]]) -> bytes:
    lines = []
    for frame, xyz in enumerate(positions):
        lines.extend(
            [
                "ITEM: TIMESTEP",
                str(20 + frame * 10),
                "ITEM: NUMBER OF ATOMS",
                str(len(xyz)),
                "ITEM: BOX BOUNDS pp pp pp",
                "0 20",
                "0 20",
                "0 20",
                "ITEM: ATOMS id x y z ix iy iz",
            ]
        )
        for i, point in enumerate(xyz, 1):
            values = [str(x % 20) for x in point] + [str(math.floor(x / 20)) for x in point]
            lines.append(" ".join([str(i), *values]))
    return ("\n".join(lines) + "\n").encode()


def request(metric: str, **settings: object) -> Data:
    # IDs 1 and 2 have nearest distances 0.3, 0.1 and 0.1 nm, then 0.3 nm.
    raw = dump([[(x, 0, 0), (2, 0, 0)] for x in (19, 21, 23, 25)])
    return dict(
        metric=metric,
        source="dump",
        units="real",
        timestep_fs=2,
        sites="all",
        files=[encode(raw)],
        **settings,
    )


def test_periodic_pair_rdf_and_exact_edges() -> None:
    r = analyze(request("rdf", radius_nm=0.4, bins=4, one_element=True))
    assert r["unit"] == "1" and r["edges_nm"] == [0, 0.1, 0.2, 0.3, 0.4]
    assert r["counts"] == (0, 2, 0, 2)
    assert r["coordination"] == (0, 0.5, 0.5, 1.0)
    assert r["values"][1] == pytest.approx(
        2 / (4 * (4 * math.pi / 3) * (0.2**3 - 0.1**3) / 8)
    )
    # A position-only dump still supports RDF. The exact outer edge is excluded.
    raw = dump([[(-1, 0, 0), (2, 0, 0)]] * 2)
    lines = raw.decode().splitlines()
    for i, line in enumerate(lines):
        if i % 11 == 8:
            lines[i] = line.replace(" ix iy iz", "")
        if i % 11 > 8:
            lines[i] = " ".join(line.split()[:4])
    files = [encode(("\n".join(lines) + "\n").encode())]
    assert analyze(
        dict(request("rdf", radius_nm=0.3, bins=3, one_element=True), files=files)
    )["counts"] == (0, 0, 0)
    with pytest.raises(ValueError, match="image flags"):
        analyze(dict(request("msd", max_lag=1), files=files))


def test_unwrapped_msd_lags_and_origin_weights(tmp_path: Path) -> None:
    q = request("msd", max_lag=3)
    r = analyze(q)
    assert r["unit"] == "nm²" and r["first_time_ps"] == 0.04
    assert r["values"] == pytest.approx([0, 0.02, 0.08, 0.18])
    assert r["origins"] == (4, 3, 2, 1) and r["lag_ps"] == pytest.approx(
        [0, 0.02, 0.04, 0.06]
    )
    assert "sem" not in r and "estimate" not in r
    raw = dump([[(x, 0, 0)] for x in (18, 21, 21, 22)])
    path = tmp_path / "test.dump"
    path.write_bytes(raw)
    trace = _dump(path, 2)
    group = trace.select(indices=[0])
    with pytest.raises(ValueError, match="unwrapped"):
        trace.msd(group, max_lag=2)
    continuous = trace.unwrap()
    result = continuous.msd(group, max_lag=2)
    assert result.values[1].to(nm**2).value == pytest.approx((0.09 + 0 + 0.01) / 3)
    assert result.values[2].value == pytest.approx((0.09 + 0.01) / 2)
    assert result.times[2].to(ps).value == pytest.approx(0.04)
    assert result.provenance["files_sha256"] == {
        "test.dump": hashlib.sha256(raw).hexdigest()
    }
    frames = continuous.frames
    with pytest.raises(ValueError, match="uniform"):
        replace(continuous, frames=frames[:-1] + (replace(frames[-1], time=1 * ps),)).msd(
            group, max_lag=1
        )


@pytest.mark.parametrize(
    "bad",
    [
        {"one_element": False},
        {"bins": True},
        {"bins": 1},
        {"bins": 501},
        {"radius_nm": 1.1},
        {"radius_nm": 0},
        {"sites": "1"},
        {"sites": "2,2"},
    ],
)
def test_bad_rdf_controls(bad: Data) -> None:
    with pytest.raises(ValueError):
        analyze(request("rdf", radius_nm=1, bins=4, one_element=True) | bad)


@pytest.mark.parametrize("lag", [-1, 0, 4, True, 1.5])
def test_invalid_msd_lag(lag: object) -> None:
    with pytest.raises(ValueError, match="lag"):
        analyze(request("msd", max_lag=lag))


def walk(seed: int, speed: int = 0) -> bytes:
    rng = random.Random(seed)
    point = [0.0, 0.0, 0.0]
    frames = []
    for _ in range(128):
        frames.append([tuple(point)])
        point = [x + (speed or rng.gauss(0, 1.0)) for x in point]
    return dump(frames)


def ensemble(n: int = 5) -> Data:
    seeds = list(range(100, 100 + n))
    return dict(
        metric="diffusion",
        source="replicas",
        units="real",
        sites="all",
        independent=True,
        timestep_fs=100,
        first_lag=1,
        last_lag=6,
        justification="Independent mean-zero steps. Short lags.",
        files=[encode(walk(s)) for s in seeds],
        seeds=seeds,
    )


def test_known_diffusion_and_student_interval() -> None:
    q = ensemble()
    r = analyze(q)
    e = r["estimate"]
    assert e["unit"] == "nm²/ps" and e["mean"] == pytest.approx(0.005, rel=0.25)
    assert e["fit_lags"] == [1, 6] and r["origins"][-1] == 122
    assert r["lag_ps"] == list(range(7))
    slopes = [v["value"] for v in e["paths"]]
    assert e["sem"] == pytest.approx(statistics.stdev(slopes) / math.sqrt(5))
    assert e["mean"] == pytest.approx(statistics.fmean(slopes))
    margin = 2.776445105 * e["sem"]
    assert e["interval95"] == pytest.approx([e["mean"] - margin, e["mean"] + margin])
    assert len(set(r["files_sha256"].values())) == 5
    assert r["provenance"]["drift"] == "retain"
    assert r["provenance"]["justification"] == q["justification"]
    assert r["independent_same_protocol_declared"]
    json.dumps(r, allow_nan=False)


@pytest.mark.parametrize(
    "changes",
    [
        {"seeds": [1, 1]},
        {"seeds": [1]},
        {"seeds": [1, True]},
        {"seeds": [0, 3]},
        {"independent": False},
        {"justification": " "},
        {"first_lag": 0},
        {"first_lag": 5},
        {"last_lag": 33},
        {"units": "metal"},
        {"source": "dump"},
        {"sites": "9"},
    ],
)
def test_bad_ensemble(changes: Data) -> None:
    with pytest.raises(ValueError):
        analyze(ensemble(2) | changes)


def test_reject_false_diffusion() -> None:
    with pytest.raises(ValueError, match="independently seeded"):
        analyze(ensemble(1))
    q = ensemble(2)
    with pytest.raises(ValueError, match="Duplicate path"):
        analyze(q | dict(files=q["files"][:1] * 2))
    with pytest.raises(ValueError, match="Duplicate path"):
        analyze(
            q | dict(files=[q["files"][0], encode(walk(100).replace(b"0 20", b"0.0 20"))])
        )
    with pytest.raises(ValueError, match="ballistic"):
        analyze(q | dict(files=[encode(walk(s, s)) for s in [1, 2]]))
    with pytest.raises(ValueError, match="fixed box"):
        analyze(
            q | dict(files=[q["files"][0], encode(walk(101).replace(b"0 20", b"0 21"))])
        )


def test_transport_dcd() -> None:
    pytest.importorskip("MDAnalysis")
    fixture = Path(__file__).parent / "fixtures" / "trajectory"

    def source(name: str) -> Data:
        return dict(
            source="dcd",
            trusted=True,
            files=[
                encode(
                    (
                        fixture
                        / (
                            "sites.pdb"
                            if name == "crossing" and suffix == ".pdb"
                            else name + suffix
                        )
                    ).read_bytes()
                )
                for suffix in [".pdb", ".dcd", ".dcd.atoms.json"]
            ],
        )

    msd = analyze(source("crossing") | dict(metric="msd", sites="31", max_lag=4))
    assert msd["values"] == pytest.approx([3 * (i * 0.2) ** 2 for i in range(5)])
    assert len(msd["files_sha256"]) == 3
    oxygen = analyze(
        source("events") | dict(metric="rdf", sites="7,14", radius_nm=0.6, bins=6)
    )
    assert oxygen["element"] == "O" and sum(oxygen["counts"]) == 3
    with pytest.raises(ValueError, match="one element"):
        analyze(source("events") | dict(metric="rdf", sites="all", radius_nm=0.6, bins=6))


def test_recorded_transport(tmp_path: Path) -> None:
    curves = Session(tmp_path, None, True).dispatch("analysis-transport", {})
    assert set(curves) == {"rdf", "msd", "diffusion"}
    rdf = curves["rdf"]
    assert sum(rdf["counts"]) == 1_798_329 and rdf["values"][18] == pytest.approx(
        2.9750496911340383
    )
    assert curves["msd"]["values"][50] == pytest.approx(0.016018370089158972)
    d = curves["diffusion"]
    assert len(d["files_sha256"]) == 5 and d["origins"][-1] == 60
    assert d["estimate"]["mean"] == pytest.approx(0.0020353702473940986)
    assert d["estimate"]["log_slope"] == pytest.approx(0.9483470972091425)
