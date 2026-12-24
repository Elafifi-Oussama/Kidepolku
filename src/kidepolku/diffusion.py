"""Lab-frame mean square displacements and a conditional 3D diffusion estimate."""

from __future__ import annotations

import hashlib
import json
import math
import statistics
from collections.abc import Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING

from ._alignment import Selection
from ._replica_stats import estimate
from .units import Quantity, nm, ps

if TYPE_CHECKING:
    from .trajectory import Trajectory


@dataclass(frozen=True)
class MSDSeries:
    """Equal-site MSD at each lag, with the number of overlapping time origins."""

    times: tuple[Quantity, ...]
    values: tuple[Quantity, ...]
    origins: tuple[int, ...]
    coordinates_sha256: str
    provenance: dict[str, object]


def _clock(trace: Trajectory) -> tuple[tuple[float, ...], float]:
    times = tuple(f.time.to(ps).value for f in trace.frames)
    dt = (times[-1] - times[0]) / (len(times) - 1)
    if dt <= 0 or any(
        not math.isclose(t - times[0], i * dt, rel_tol=1e-10, abs_tol=1e-10 * dt)
        for i, t in enumerate(times)
    ):
        raise ValueError("Expected uniform increasing times.")
    return times, dt


def measure_msd(trace: Trajectory, selection: Selection, max_lag: int) -> MSDSeries:
    """Average squared 3D displacements over sites and all available origins."""
    trace._check_identities()
    n = len(trace.frames)
    if type(max_lag) is not int or not 1 <= max_lag < n:
        raise ValueError("Use a positive maximum lag smaller than the frame count.")
    if trace.transforms != ("no_jump",) or trace.alignments:
        raise ValueError("Use unwrapped paths without fits.")
    if trace.atoms != selection.topology or any(
        f.box is None or f.box != trace.frames[0].box for f in trace.frames
    ):
        raise ValueError("Require matching ordered identities and one fixed box.")
    _, dt = _clock(trace)
    xyz = [
        [tuple(x.to(nm).value for x in f.positions[i]) for f in trace.frames]
        for i in selection.indices
    ]
    digest = hashlib.sha256(json.dumps(xyz, allow_nan=False).encode()).hexdigest()
    curve = [0.0]
    for k in range(1, max_lag + 1):
        summed = math.fsum(
            math.dist(p[t], p[t + k]) ** 2 for p in xyz for t in range(n - k)
        )
        curve.append(summed / ((n - k) * len(xyz)))
    return MSDSeries(
        tuple(k * dt * ps for k in range(max_lag + 1)),
        tuple(v * nm**2 for v in curve),
        tuple(n - k for k in range(max_lag + 1)),
        digest,
        dict(
            method="3D all origins, equal sites, lab frame without a fit",
            selection=selection.indices,
            coordinates_sha256=digest,
            files_sha256=dict(trace.files_sha256),
            transforms=trace.transforms,
            dt_ps=dt,
            max_lag=max_lag,
            drift="retain",
            uncertainty="Origins overlap. No independent-sample SEM.",
        ),
    )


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
    times, dt = _clock(first)
    seen: set[str] = set()
    records = []
    curves = []
    slopes = []
    lags = [i * dt for i in range(hi + 1)]
    for seed, trace in paths.items():
        if (
            tuple(f.time.to(ps).value for f in trace.frames) != times
            or trace.frames[0].box != first.frames[0].box
        ):
            raise ValueError("Paths need matching identities, fixed box and timestamps.")
        series = trace.msd(selection, max_lag=hi)
        digest = series.coordinates_sha256
        hashes = {digest} | {
            h for name, h in trace.files_sha256.items() if name.endswith((".dcd", ".dump"))
        }
        if hashes & seen:
            raise ValueError("Duplicate path under another seed.")
        seen.update(hashes)
        curve = [value.value for value in series.values]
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
            intercept_nm2=statistics.linear_regression(
                lags[lo:], mean_curve[lo:]
            ).intercept,
            dt_ps=dt,
            selection=selection.indices,
            drift=drift,
            justification=justification,
            log_slope_screen=[0.8, 1.2],
            limits="Conditional only. Verify drift, independence and fit regime separately.",
        ),
    )
