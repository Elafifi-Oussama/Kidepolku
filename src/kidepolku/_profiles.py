"""Small trajectory profiles with explicit selections and coordinate conventions."""

from __future__ import annotations

import math
import statistics
from dataclasses import dataclass
from typing import TYPE_CHECKING

from ._alignment import Selection, check_reference
from .units import Quantity, nm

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
