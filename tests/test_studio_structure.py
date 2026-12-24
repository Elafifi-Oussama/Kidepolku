"""Small mapped trajectories with known periodic geometry and checked Studio reports."""

import base64
import hashlib
import json
import math
from pathlib import Path

import pytest

from kidepolku.studio._analysis import analyze
from kidepolku.studio._science import Data
from kidepolku.studio._server import Session

ROOT = Path(__file__).parent / "fixtures" / "trajectory"


def _files(name: str, *, evidence: Data | None = None, flags: bool = True) -> list[str]:
    pytest.importorskip("MDAnalysis")
    pdb = (ROOT / f"{name}.pdb").read_bytes()
    dcd = (ROOT / f"{name}.dcd").read_bytes()
    writer = json.loads((ROOT / f"{name}.dcd.atoms.json").read_bytes())
    if not flags:
        del writer["image_flags"]
    if evidence is not None:
        # Synthetic weights for H1, O2, C3 and O4 in writer order, not serial order.
        writer["analysis"] = (
            dict(
                pdb_sha256=hashlib.sha256(pdb).hexdigest(),
                masses_g_mol=[1, 16, 12, 16],
                bonds=[[7, 31], [7, 92], [92, 14]],
            )
            | evidence
        )
    return [base64.b64encode(b).decode() for b in (pdb, dcd, json.dumps(writer).encode())]


def _read(files: list[str], metric: str, **settings: object) -> Data:
    return analyze(dict(source="dcd", trusted=True, files=files, metric=metric, **settings))


def test_playback_keeps_selection_order_and_never_infers_links() -> None:
    files = _files("events", evidence={})
    saved = _read(files, "viewer", sites="7,31", coordinates="saved")
    restored = _read(files, "viewer", sites="7,31", coordinates="continuous")
    assert restored["unit"] == "nm"
    assert restored["atom_ids"] == [7, 31] and restored["symbols"] == ["O", "H"]
    assert restored["links"] == [(1, 2)] and saved["links"] == []
    assert saved["times_ps"] == pytest.approx([0, 0.01, 0.02])
    assert saved["positions_nm"][0][1] == [0, 1, 1]
    assert restored["positions_nm"][0][1] == [2, 1, 1]
    with pytest.raises(ValueError, match="image flags"):
        _read(
            _files("events", flags=False), "viewer", sites="all", coordinates="continuous"
        )
    with pytest.raises(ValueError, match="saved or continuous"):
        _read(files, "viewer", sites="all", coordinates="automatic")


def test_gyration_recovers_periodic_diatomic_moment() -> None:
    files = _files("events", evidence={})
    report = _read(files, "gyration", sites="31,7", whole=True)
    # Two sites 0.1 nm apart, Rg = separation * sqrt(m1*m2)/(m1+m2).
    assert report["values"] == pytest.approx([0.1 * 4 / 17] * 3)
    assert report["sem"] is None and report["warnings"]
    with pytest.raises(ValueError, match="whole"):
        _read(files, "gyration", sites="all", whole=False)
    with pytest.raises(ValueError, match="masses"):
        _read(_files("events"), "gyration", sites="all", whole=True)


@pytest.mark.parametrize(
    ("change", "error"),
    [
        ({"pdb_sha256": "0" * 64}, "SHA-256"),
        ({"masses_g_mol": [1, 2]}, "positive mass"),
        ({"masses_g_mol": [1, 0, 12, 16]}, "positive mass"),
        ({"masses_g_mol": [True, 16, 12, 16]}, "positive mass"),
        ({"masses_g_mol": [1, 16, math.inf, 16]}, "positive mass"),
        ({"bonds": [[7, 92], [92, 7]]}, "Duplicate bond"),
        ({"bonds": [[7, 7]]}, "two distinct"),
        ({"bonds": [[7, 1]]}, "two distinct"),
        ({"bonds": [[7, 31.0]]}, "two distinct"),
        ({"masses": []}, "Writer analysis"),
    ],
)
def test_invalid_writer_evidence_is_never_ignored(change: Data, error: str) -> None:
    with pytest.raises(ValueError, match=error):
        _read(_files("events", evidence=change), "viewer", sites="all", coordinates="saved")


def test_hydrogen_bond_strict_geometry_and_topology() -> None:
    files = _files("events", evidence={})
    settings = dict(sites="7,31,14", cutoff_nm=0.35, angle_deg=150)
    result = _read(files, "hbonds", **settings)
    assert result["atom_ids"] == [7, 31, 14]
    assert result["occupancy"] == 1 / 3 and result["present"] == [True, False, False]
    assert result["values"] == pytest.approx([0.3, 0.5, math.sqrt(0.05)])
    assert result["angles_deg"] == pytest.approx([180, 180, 90])
    assert (
        result["provenance"]["topology_sha256"]
        == hashlib.sha256(base64.b64decode(files[2])).hexdigest()
    )
    strict = _read(files, "hbonds", sites="7,31,14", cutoff_nm=0.3, angle_deg=90)
    assert not any(strict["present"])
    with pytest.raises(ValueError, match="map with bonds"):
        _read(_files("events"), "hbonds", **settings)
    with pytest.raises(ValueError, match="assigned donor"):
        _read(_files("events", evidence={"bonds": [[31, 14]]}), "hbonds", **settings)
    for ids in ("7,31", "31,7,14", "7,31,31", "7,31,32"):
        with pytest.raises(ValueError):
            _read(files, "hbonds", sites=ids, cutoff_nm=0.35, angle_deg=150)


def test_alpha_trace_and_contact_map() -> None:
    files = _files("backbone")
    with pytest.raises(ValueError, match="continuous"):
        _read(files, "viewer", sites="CA", coordinates="saved")
    view = _read(files, "viewer", sites="CA", coordinates="continuous")
    assert view["links"] == [(1, 2), (2, 3)]
    result = _read(files, "contact_map", cutoff_nm=0.5)
    assert result["atom_ids"] == view["atom_ids"] == [2, 6, 10]
    assert result["labels"] == ["A ALA1", "A GLY2", "A ALA3"]
    for i, row in enumerate(result["counts"]):
        for j, count in enumerate(row):
            if i == j:
                assert count is None
            else:
                assert count == sum(
                    math.dist(x[i], x[j]) < 0.5 for x in view["positions_nm"]
                )
    assert result["pairs_seen"] > 0
    with pytest.raises(ValueError):
        _read(_files("events"), "contact_map", cutoff_nm=0.8)


def test_dump_playback_has_only_declared_positions() -> None:
    dump = "".join(
        f"""ITEM: TIMESTEP
{step}
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp pp
0 20
0 20
0 20
ITEM: ATOMS id x y z ix iy iz
2 7 1 1 0 0 0
1 {x} 1 1 {step} 0 0
"""
        for step, x in enumerate((19, 1))
    )
    data = dict(
        source="dump",
        units="real",
        timestep_fs=2,
        sites="1,2",
        files=[base64.b64encode(dump.encode()).decode()],
    )
    result = analyze(dict(**data, metric="viewer", coordinates="continuous"))
    assert result["links"] == [] and result["labels"] == ["Atom ID 1", "Atom ID 2"]
    assert result["positions_nm"][1][0][0] == pytest.approx(2.1)
    for metric in ("contact_map", "gyration", "hbonds"):
        with pytest.raises(ValueError, match="supported"):
            analyze(dict(**data, metric=metric))


def test_recorded_ubiquitin_reports_use_one_run(tmp_path: Path) -> None:
    reports = Session(tmp_path, None, True).dispatch("analysis-protein", {})
    view = reports["viewer"]
    for result in reports.values():
        assert result["files_sha256"] == view["files_sha256"]
        assert result["example"]["minimum_status"] == "constrained_cap_observed"
        assert result["atoms"] == 1231 and result["frames"] == 31
    assert view["last_time_ps"] == pytest.approx(1.2)
    assert len(view["links"]) == 75
    rg = reports["gyration"]
    assert rg["mean"] == pytest.approx(1.19059625, abs=1e-8) and rg["sem"] is None
    h = reports["hbonds"]
    assert h["occupancy"] == 28 / 31
    assert h["present"] == [
        d < 0.35 and a > 150 for d, a in zip(h["values"], h["angles_deg"], strict=True)
    ]
    table = reports["contact_map"]
    assert table["pairs_seen"] == 351 and table["persistent_pairs"] == 303
    counts = table["counts"]
    assert table["atom_ids"] == view["atom_ids"]
    assert len(counts) == 76
    for i, row in enumerate(counts):
        assert row[i] is None
        for j in range(i):
            assert (
                row[j]
                == counts[j][i]
                == sum(
                    math.dist(frame[i], frame[j]) < 0.8 for frame in view["positions_nm"]
                )
            )
