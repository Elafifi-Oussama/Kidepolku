"""Equal-weight Cartesian RMSD on ordered sites with an explicit fit decision."""

from __future__ import annotations

import math
import warnings
from collections.abc import Mapping
from dataclasses import asdict, dataclass
from typing import TYPE_CHECKING

from ._alignment import Alignment, Selection, check_reference
from .diagnostics import Diagnostics, _UnresolvedWindow, diagnose
from .units import Quantity, nm

if TYPE_CHECKING:
    from .trajectory import Trajectory


@dataclass(frozen=True)
class RMSDSeries:
    """One RMSD per saved time. Use summary.uncertainty only if available."""

    times: tuple[Quantity, ...]
    values: tuple[Quantity, ...]
    summary: Diagnostics | None
    warnings: tuple[str, ...]
    selection: Selection
    reference_frame: int
    align: bool
    transforms: tuple[str, ...]
    alignments: tuple[Alignment, ...]
    files_sha256: Mapping[str, str]

    @property
    def provenance(self) -> dict[str, object]:
        """Record site order, reference, prior transforms and statistical window."""
        return {
            "method": "Cartesian RMSD",
            "weighting": "uniform",
            "unit": "nm",
            "selection": self.selection.indices,
            "atoms": [asdict(atom) for atom in self.selection.atoms],
            "reference_frame": self.reference_frame,
            "align": self.align,
            "alignment_method": "Kabsch" if self.align else None,
            "transforms": self.transforms,
            "alignment_history": [
                {
                    "method": fit.method,
                    "weighting": fit.weighting,
                    "selection": fit.selection.indices,
                    "reference_frame": fit.reference_frame,
                    "numpy_version": fit.numpy_version,
                }
                for fit in self.alignments
            ],
            "files_sha256": dict(self.files_sha256),
            "diagnostics": self.summary.provenance if self.summary else None,
            "warnings": self.warnings,
        }


def cartesian_rmsd(
    trace: Trajectory, selection: Selection, reference: int
) -> list[Quantity]:
    """Cartesian deviations in the requested coordinates, without a time-series fit."""
    target = trace.frames[reference].positions
    indices = selection.indices
    values = []
    for frame in trace.frames:
        squared = math.fsum(
            (a.to(nm).value - b.to(nm).value) ** 2
            for i in indices
            for a, b in zip(frame.positions[i], target[i], strict=True)
        )
        values.append(math.sqrt(squared / len(indices)) * nm)
    return values


def measure_rmsd(
    trace: Trajectory, selection: Selection, reference: int, align: bool
) -> RMSDSeries:
    """Measure distances in the chosen coordinates without removing any frame."""
    if type(align) is not bool:
        raise ValueError("Choose align=True or align=False explicitly.")
    if align:
        trace = trace.align(selection, reference=reference)
    else:
        check_reference(trace, selection, reference)
    values = cartesian_rmsd(trace, selection, reference)
    times = tuple(frame.time for frame in trace.frames)
    try:
        summary = diagnose(values, times=times)
        issues = summary.warnings
    except _UnresolvedWindow as exc:
        summary = None
        issues = (f"RMSD uncertainty unavailable. {exc}",)
        warnings.warn(issues[0], RuntimeWarning, stacklevel=3)
    return RMSDSeries(
        times,
        tuple(values),
        summary,
        issues,
        selection,
        reference,
        align,
        trace.transforms,
        trace.alignments,
        trace.files_sha256,
    )
