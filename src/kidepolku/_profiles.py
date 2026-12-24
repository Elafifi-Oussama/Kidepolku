"""Small trajectory profiles with explicit selections and coordinate conventions."""

from __future__ import annotations

import math
import statistics
from collections.abc import Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING

from ._alignment import Selection, check_reference
from .diagnostics import Diagnostics, _UnresolvedWindow, diagnose
from .molecule import magnitude
from .units import Quantity, g_per_mol, nm

if TYPE_CHECKING:
    from .trajectory import Trajectory, TrajectoryFrame


@dataclass(frozen=True)
class RMSFProfile:
    """Per-site population fluctuation and optional independently centered block values."""

    selection: Selection
    values: tuple[Quantity, ...]
    blocks: tuple[tuple[Quantity, ...], ...]
    provenance: dict[str, object]


def _fluctuation(
    frames: tuple[TrajectoryFrame, ...], indices: tuple[int, ...]
) -> tuple[Quantity, ...]:
    result = []
    for i in indices:
        axes = zip(*(f.positions[i] for f in frames), strict=True)
        variance = math.fsum(
            statistics.pvariance(x.to(nm).value for x in axis) for axis in axes
        )
        result.append(math.sqrt(variance) * nm)
    return tuple(result)


def rmsf(
    trace: Trajectory,
    selection: Selection,
    fit: Selection,
    reference: int,
    block_size: int | None,
) -> RMSFProfile:
    """Fit once to a fixed frame. Recompute the temporal centroid in each requested block."""
    check_reference(trace, selection, reference)
    n = len(trace.frames)
    if n < 2 or trace.alignments:
        raise ValueError("Supply at least two frames before fitting.")
    if block_size is not None and (
        type(block_size) is not int
        or block_size < 2
        or n % block_size
        or 2 * block_size > n
    ):
        raise ValueError("Use at least two complete blocks of at least two frames each.")
    aligned = trace.align(fit, reference=reference)
    frames = aligned.frames
    blocks = (
        ()
        if block_size is None
        else tuple(
            _fluctuation(frames[i : i + block_size], selection.indices)
            for i in range(0, n, block_size)
        )
    )
    return RMSFProfile(
        selection,
        _fluctuation(frames, selection.indices),
        blocks,
        dict(
            method="RMSF about per-site mean, denominator N",
            unit="nm",
            fit=fit.indices,
            selection=selection.indices,
            alignment="uniform Kabsch",
            reference=reference,
            numpy=aligned.alignments[-1].numpy_version,
            transforms=aligned.transforms,
            frames=trace.frame_indices,
            block_size=block_size,
            files_sha256=dict(trace.files_sha256),
            uncertainty="No independent block or sampling error claim.",
        ),
    )


@dataclass(frozen=True)
class Gyration:
    """Mass-weighted per-frame sizes in nm with uncertainty only when resolvable."""

    times: tuple[Quantity, ...]
    values: tuple[Quantity, ...]
    mean: Quantity
    summary: Diagnostics | None
    warnings: tuple[str, ...]
    provenance: dict[str, object]


def radii(
    frames: tuple[TrajectoryFrame, ...],
    indices: tuple[int, ...],
    weights: tuple[float, ...],
) -> list[Quantity]:
    """Take whole-chain mass moments without treating a reader chunk as a sample window."""
    total = math.fsum(weights)
    values = []
    for frame in frames:
        xyz = [tuple(q.to(nm).value for q in frame.positions[i]) for i in indices]
        center = tuple(
            math.fsum(w * x for w, x in zip(weights, axis, strict=True)) / total
            for axis in zip(*xyz, strict=True)
        )
        moment = math.fsum(
            w * math.dist(p, center) ** 2 for w, p in zip(weights, xyz, strict=True)
        )
        values.append(math.sqrt(moment / total) * nm)
    return values


def gyration(
    trace: Trajectory, selection: Selection, masses: Mapping[int, Quantity], whole: bool
) -> Gyration:
    """Check PDB serials and take moments around each frame's mass centre."""
    check_reference(trace, selection, 0)
    if whole is not True:
        raise ValueError(
            "Confirm whole coordinates. Unwrapping alone cannot repair a split molecule."
        )
    serials = tuple(a.serial for a in selection.atoms)
    if (
        len(set(serials)) != len(serials)
        or not isinstance(masses, Mapping)
        or any(type(i) is not int for i in masses)
        or set(masses) != set(serials)
    ):
        raise ValueError("Supply exactly one mass per selected PDB serial.")
    weights = tuple(magnitude(masses[i], g_per_mol, "Mass") for i in serials)
    if min(weights) <= 0:
        raise ValueError("Require strictly positive masses.")
    values = radii(trace.frames, selection.indices, weights)
    times = tuple(frame.time for frame in trace.frames)
    try:
        summary = diagnose(values, times=times)
        issues = summary.warnings
    except _UnresolvedWindow as exc:
        summary = None
        issues = (f"Uncertainty unavailable. {exc}",)
    return Gyration(
        times,
        tuple(values),
        statistics.fmean(q.value for q in values) * nm,
        summary,
        issues,
        dict(
            method="mass-weighted radius about instantaneous COM",
            unit="nm",
            whole_confirmed=True,
            serials=serials,
            masses_g_mol=weights,
            selection=selection.indices,
            frames=trace.frame_indices,
            transforms=trace.transforms,
            files_sha256=dict(trace.files_sha256),
            warnings=issues,
            diagnostics=summary.provenance if summary else None,
        ),
    )
