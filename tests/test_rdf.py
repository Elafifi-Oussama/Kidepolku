"""Finite cell normalization vs independent ordered neighbour shell counts."""

import math
from dataclasses import replace
from itertools import permutations, product
from pathlib import Path

import pytest

from kidepolku import Box, Trajectory, nm
from kidepolku.units import one


def read(name: str) -> Trajectory:
    pytest.importorskip("MDAnalysis")
    root = Path(__file__).parent / "fixtures" / "trajectory"
    return Trajectory.open(root / f"{name}.pdb", root / f"{name}.dcd")


def test_rdf() -> None:
    trace = read("events")
    oxygen = trace.select(element="O")
    edges = [x * nm for x in (0, 0.3, 0.4, 0.6)]
    result = trace.rdf(oxygen, edges=edges)
    # D-A distances 0.30, 0.50 and sqrt(0.05). 0.30 belongs to bin two.
    assert result.counts == (1, 1, 1)
    assert result.coordination == pytest.approx((1 / 3, 2 / 3, 1))
    for value, volume in zip(result.values, (0.027, 0.037, 0.152), strict=True):
        assert value.to(one).value == pytest.approx(8 / (4 * math.pi * volume))
    assert trace.unwrap().rdf(oxygen, edges=edges).counts == result.counts
    print(result.values)
    assert result.provenance["files_sha256"] == trace.files_sha256
    assert trace.rdf(oxygen, edges=edges[:2]).counts == (1,)


def test_ordered_count() -> None:
    trace = read("backbone")
    oxygen = trace.select(element="O")
    sides = [5, 6, 5, 6, 5]
    trace = replace(
        trace,
        frames=tuple(
            replace(f, box=Box.cubic(side * nm))
            for f, side in zip(trace.frames, sides, strict=True)
        ),
    )
    edges = (0.0, 0.45, 0.82, 1.37, 2.0)
    out = trace.rdf(oxygen, edges=[x * nm for x in edges])
    assert len(oxygen.indices) == 3
    for k, (lo, hi) in enumerate(zip(edges[:-1], edges[1:], strict=True)):
        expected = 0
        ideal = 0.0
        for f, side in zip(trace.frames, sides, strict=True):
            for i, j in permutations(oxygen.indices, 2):
                a, b = [[x.value for x in f.positions[s]] for s in (i, j)]
                r = min(
                    math.dist(a, [b[0] + x, b[1] + y, b[2] + z])
                    for x, y, z in product((-side, 0, side), repeat=3)
                )
                expected += int(lo <= r < hi)
            ideal += 3 * (2 / side**3) * 4 * math.pi * (hi**3 - lo**3) / 3
        assert out.counts[k] * 2 == expected
        assert out.values[k].value == pytest.approx(expected / ideal)
    assert out.coordination[-1] == 2


def test_invalid_shells() -> None:
    trace = read("events")
    for indices, edges in [
        ([1], (0, 1)),
        ([0, 1], (0, 1)),
        ([1, 3], (0, 1.1)),
        ([1, 3], (0, 0.3, 0.3)),
        ([1, 3], (0.1, 0.2)),
    ]:
        with pytest.raises(ValueError):
            trace.rdf(trace.select(indices=indices), edges=[x * nm for x in edges])
