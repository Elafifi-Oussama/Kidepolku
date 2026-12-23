"""Synthetic geometric sites from the project's linear4 schema, without force-field claims.

OpenMM DCDFile, 2 nm box. Relative to D, H is at (0.1,0,0) nm and A takes
(0.3,0,0), (0.5,0,0), (0.1,0.2,0), wrapping through the positive x face.
"""

import math
from dataclasses import replace
from pathlib import Path

import pytest

from kidepolku import Topology, Trajectory, nm

ROOT = Path(__file__).parent / "fixtures" / "trajectory"


def test_events() -> None:
    distances = pytest.importorskip("MDAnalysis.lib.distances")
    tr = Trajectory.open(ROOT / "events.pdb", ROOT / "events.dcd")
    top = Topology.read(ROOT / "events.json")
    table = tr.hbonds(
        top,
        donor=7,
        hydrogen=31,
        acceptor=14,
        max_distance=0.35 * nm,
        min_angle_degrees=150,
    )
    assert (
        table.occupancy == 1 / 3
        and table.provenance["topology_sha256"] == top.source_sha256
    )
    assert [r.present for r in table.events] == [True, False, False]
    assert [r.within_distance for r in table.events] == [True, False, True]
    assert [r.above_angle for r in table.events] == [True, True, False]
    assert [r.distance.value for r in table.events] == pytest.approx(
        [0.3, 0.5, math.sqrt(0.05)]
    )
    assert [r.angle_degrees for r in table.events] == pytest.approx([180, 180, 90])
    import importlib

    np = importlib.import_module("numpy")
    for f, r in zip(tr.frames, table.events, strict=True):
        points = [np.array([q.value for q in f.positions[i]]) for i in (1, 0, 3)]
        assert math.degrees(
            distances.calc_angles(*points, box=np.array([2, 2, 2, 90, 90, 90]))
        ) == pytest.approx(r.angle_degrees, abs=0.0001)


def test_assignments() -> None:
    pytest.importorskip("MDAnalysis")
    tr = Trajectory.open(ROOT / "events.pdb", ROOT / "events.dcd")
    top = Topology.read(ROOT / "events.json")
    for t, d, h, a in [
        (top, 92, 31, 14),
        (top, 31, 7, 14),
        (top, 7, 31, 31),
        (replace(top, atoms=top.atoms[::-1]), 7, 31, 14),
    ]:
        with pytest.raises(ValueError):
            tr.hbonds(
                t,
                donor=d,
                hydrogen=h,
                acceptor=a,
                max_distance=0.35 * nm,
                min_angle_degrees=150,
            )
    assert (
        tr.hbonds(
            top,
            donor=7,
            hydrogen=31,
            acceptor=14,
            max_distance=0.3 * nm,
            min_angle_degrees=90,
        ).occupancy
        == 0
    )
