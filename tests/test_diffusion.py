"""Gaussian walks, fixed seeds 100–131, 512 frames, lags 1–16 and 12% tolerance."""

import math
import random
from dataclasses import replace

import pytest

from kidepolku import Box, Trajectory, diffusion, nm, ps
from kidepolku.trajectory import AtomIdentity, TrajectoryFrame


def path(seed: int, n: int, ballistic: bool = False) -> Trajectory:
    atoms = (AtomIdentity(1, "X", "Ar", "A", 1, "SYN"),)
    box = Box.cubic(4 * nm)
    rng = random.Random(seed)
    frames = []
    x = [2.0, 2.0, 2.0]
    for t in range(n):
        pos = tuple((a % 4) * nm for a in x)
        i, j, k = (math.floor(a / 4) for a in x)
        frames.append(
            TrajectoryFrame(
                t, t, t * ps, ((pos[0], pos[1], pos[2]),), box, ((i, j, k),), atoms
            )
        )
        x = [v + (0.01 * seed if ballistic else rng.gauss(0, 0.1)) for v in x]
    return Trajectory(atoms, tuple(frames), {}, "synthetic").unwrap()


def test_known_walk() -> None:
    walks = {s: path(s, 512) for s in range(100, 132)}
    probe = walks[100].select(indices=[0])
    result = diffusion(
        walks,
        probe,
        fit_lags=(1, 16),
        drift="retain",
        justification="Independent mean-zero increments. Fixed short lags.",
    )
    assert result.msd[0] == 0 * nm**2
    assert result.msd[1].value == pytest.approx(0.03, rel=0.04)
    assert result.times[-1] == 16 * ps
    assert result.mean.to(nm**2 / ps).value == pytest.approx(0.005, rel=0.12)
    assert result.exponent == pytest.approx(1, abs=0.1)
    assert (result.interval95[1] - result.mean).value == pytest.approx(
        result.sem.value * 2.039513446, rel=1e-8
    )
    records = result.provenance["paths"]
    assert isinstance(records, list) and len(records) == 32
    print(result.mean, result.sem, result.interval95, result.exponent, result.msd[1])


def test_ballistic_and_duplicates() -> None:
    a, b = path(1, 32, True), path(2, 32, True)

    def check(other: Trajectory) -> None:
        diffusion(
            {1: a, 2: other},
            a.select(indices=[0]),
            fit_lags=(1, 5),
            drift="retain",
            justification="Control",
        )

    with pytest.raises(ValueError, match="ballistic.*2"):
        check(b)
    with pytest.raises(ValueError, match="Duplicate"):
        check(a)
    with pytest.raises(ValueError, match="unwrapped"):
        check(replace(b, transforms=()))
    with pytest.raises(ValueError, match="timestamps"):
        check(replace(b, frames=b.frames[:-1]))
