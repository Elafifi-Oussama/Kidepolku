"""Small-sample inference on independent replica means, without pooling frames."""

import math
import statistics
from collections.abc import Sequence
from functools import lru_cache


@lru_cache(maxsize=128)
def t95(df: int) -> float:
    """Return the two-sided 95% Student critical value for integer df.

    With t = sqrt(df) tan(theta), the central probability is the integral
    of cos(theta)**(df-1) from zero to theta divided by its integral to pi/2.
    Integrate by parts in steps of two from the df=1 or df=2 base case.
    """
    if df < 1:
        raise ValueError("Student intervals need at least two replicas.")
    lo, hi = 0.0, 13.0  # t(1, 0.975) = 12.706...
    for _ in range(55):
        t = (lo + hi) / 2
        angle = math.atan(t / math.sqrt(df))
        s, c = math.sin(angle), math.cos(angle)
        if df % 2:
            k, mass, term = 1, 2 * angle / math.pi, 2 * s * c / math.pi
        else:
            k, mass, term = 2, s, s * c**2 / 2
        while k < df:
            mass += term
            term *= c**2 * (k + 1) / (k + 2)
            k += 2
        if mass < 0.95:
            lo = t
        else:
            hi = t
    return (lo + hi) / 2


def estimate(means: Sequence[float]) -> tuple[float, float, float, float]:
    """Return the equally weighted mean, between-replica SEM and 95% limits."""
    n = len(means)
    if n < 2:
        raise ValueError("Keep at least two independent replicas.")
    mean = statistics.fmean(means)
    sem = statistics.stdev(means) / math.sqrt(n)
    margin = t95(n - 1) * sem
    return mean, sem, mean - margin, mean + margin


def distances(means: list[float]) -> list[float | None]:
    """Absolute externally studentized contrasts against all other replicas."""
    if len(means) < 3:
        return [None] * len(means)
    scores: list[float | None] = []
    for i, value in enumerate(means):
        peers = means[:i] + means[i + 1 :]
        gap = abs(value - statistics.fmean(peers))
        scale = statistics.stdev(peers) * math.sqrt(1 + 1 / len(peers))
        scores.append(gap / scale if scale else (math.inf if gap else 0.0))
    return scores
