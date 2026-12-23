"""One three-dimensional, lab-frame random-walk diffusion diagnostic."""

from __future__ import annotations

import hashlib
import json
import math
import statistics
from collections.abc import Mapping
from dataclasses import dataclass

from ._alignment import Selection
from ._replica_stats import estimate
from .trajectory import Trajectory
from .units import Quantity, nm, ps


@dataclass(frozen=True)
class Diffusion:
    """All-origin mean square displacements and a conditional between-path estimate."""

    times: tuple[Quantity, ...]
    msd: tuple[Quantity, ...]
    estimates: tuple[Quantity, ...]
    mean: Quantity
    sem: Quantity
    interval95: tuple[Quantity, Quantity]
    exponent: float
    provenance: dict[str, object]


def diffusion(
    paths: Mapping[int, Trajectory],
    selection: Selection,
    *,
    fit_lags: tuple[int, int],
    drift: str,
    justification: str,
) -> Diffusion:
    """Estimate slope/6 in a declared inclusive lag window on independently seeded paths."""
    if len(paths) < 2 or any(type(seed) is not int or seed < 0 for seed in paths):
        raise ValueError("Supply at least two independent paths keyed by integer seed.")
    if drift != "retain" or not isinstance(justification, str) or not justification.strip():
        raise ValueError(
            "Only drift='retain' is supported. Justify a drift-free lab frame and fit window."
        )
    first = next(iter(paths.values()))
    n = len(first.frames)
    lo, hi = fit_lags
    if type(lo) is not int or type(hi) is not int or not 1 <= lo <= hi - 2 or 4 * hi > n:
        raise ValueError("Use at least three positive lag indices up to N/4 inclusive.")
    times = tuple(f.time.to(ps).value for f in first.frames)
    dt = times[1] - times[0]
    if dt <= 0 or any(
        not math.isclose(t - times[0], i * dt, abs_tol=1e-10) for i, t in enumerate(times)
    ):
        raise ValueError("Expected uniform increasing times.")
    seen: set[str] = set()
    records = []
    curves = []
    slopes = []
    lags = [i * dt for i in range(hi + 1)]
    for seed, trace in paths.items():
        trace._check_identities()
        if trace.transforms != ("no_jump",) or trace.alignments:
            raise ValueError("Use unwrapped paths without fits.")
        if (
            trace.atoms != selection.topology
            or tuple(f.time.to(ps).value for f in trace.frames) != times
            or any(f.box is None or f.box != first.frames[0].box for f in trace.frames)
        ):
            raise ValueError("Paths need matching identities, fixed box and timestamps.")
        xyz = [
            [tuple(x.to(nm).value for x in f.positions[i]) for f in trace.frames]
            for i in selection.indices
        ]
        digest = hashlib.sha256(json.dumps(xyz, allow_nan=False).encode()).hexdigest()
        hashes = {digest} | {
            h for name, h in trace.files_sha256.items() if name.endswith(".dcd")
        }
        if hashes & seen:
            raise ValueError("Duplicate path under another seed.")
        seen.update(hashes)
        curve = [0.0]
        for k in range(1, hi + 1):
            summed = math.fsum(
                math.dist(p[t], p[t + k]) ** 2 for p in xyz for t in range(n - k)
            )
            curve.append(summed / ((n - k) * len(xyz)))
        curves.append(curve)
        slopes.append(statistics.linear_regression(lags[lo:], curve[lo:]).slope / 6)
        records.append(
            dict(
                seed=seed, files_sha256=dict(trace.files_sha256), coordinates_sha256=digest
            )
        )
    mean_curve = tuple(statistics.fmean(ys) for ys in zip(*curves, strict=True))
    if min(mean_curve[lo:]) <= 0:
        raise ValueError("Zero displacement in fit window.")
    exponent = statistics.linear_regression(
        [math.log(x) for x in lags[lo:]], [math.log(y) for y in mean_curve[lo:]]
    ).slope
    if not 0.8 <= exponent <= 1.2:
        raise ValueError(f"Non-diffusive or ballistic window, log slope {exponent:.4g}.")
    mean, se, lower, upper = estimate(slopes)
    if mean <= 0 or se == 0:
        raise ValueError("Unresolved positive slope or between-path variation.")
    unit = nm**2 / ps
    return Diffusion(
        tuple(t * ps for t in lags),
        tuple(y * nm**2 for y in mean_curve),
        tuple(s * unit for s in slopes),
        mean * unit,
        se * unit,
        (lower * unit, upper * unit),
        exponent,
        dict(
            method="3D all origins, linear fit with intercept / 6, equal path t95",
            paths=records,
            fit_lags=fit_lags,
            dt_ps=dt,
            selection=selection.indices,
            drift=drift,
            justification=justification,
            log_slope_screen=[0.8, 1.2],
            limits="Conditional only. Verify drift, independence and fit regime separately.",
        ),
    )
