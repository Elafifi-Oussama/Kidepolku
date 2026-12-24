"""Shared input for geometric measurements of a fixed OpenMM pocket selection."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

Point = tuple[float, float, float]
Frame = tuple[Point, ...]


@dataclass(frozen=True)
class Window:
    """Continuous heavy-atom coordinates in nm after the global protein Cα fit.

    Index the same sites in reference (run step zero) and each frame (one phase).
    Residue keys are system labels such as A:TRP40. Values map atom name to
    local coordinate index. Ligand indices preserve atom order. At least two
    validated finite frames per phase, with uniform sampling in ps.
    """

    residues: dict[str, dict[str, int]]
    ligand: tuple[int, ...]
    serials: tuple[int, ...]
    reference: Frame
    frames: tuple[Frame, ...]
    times_ps: tuple[float, ...]


@dataclass(frozen=True)
class Row:
    """One result per site or pair plus optional timeline in the same unit."""

    sites: tuple[str, ...]
    value: float | None
    series: tuple[float | None, ...] = ()
    note: str = ""
    details: dict[str, Any] = field(default_factory=dict)
