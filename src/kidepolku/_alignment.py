"""Ordered site selections and unweighted least-squares rigid transforms."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from importlib import import_module
from typing import TYPE_CHECKING, Any

from .units import Quantity, nm

if TYPE_CHECKING:
    from .trajectory import AtomIdentity, Trajectory, TrajectoryFrame


@dataclass(frozen=True)
class Selection:
    """Zero-based indices bound to an exact ordered topology."""

    topology: tuple[AtomIdentity, ...] = field(repr=False)
    indices: tuple[int, ...]

    def __post_init__(self) -> None:
        if not self.indices:
            raise ValueError("The selection is empty. Check the atom labels and filters.")
        if any(type(i) is not int or not 0 <= i < len(self.topology) for i in self.indices):
            raise ValueError("Use zero-based integer indices within the topology.")
        if len(set(self.indices)) != len(self.indices):
            raise ValueError("The selection contains duplicate indices.")

    @property
    def atoms(self) -> tuple[AtomIdentity, ...]:
        """Return the selected identities in pairing order."""
        return tuple(self.topology[i] for i in self.indices)

    def __bool__(self) -> bool:
        raise TypeError("Combine selections with and_(), or_() or not_().")

    def _combine(self, other: Selection, *, union: bool) -> Selection:
        if self.topology != other.topology:
            raise ValueError("Selections have different ordered atom identities.")
        left, right = set(self.indices), set(other.indices)
        members = left | right if union else left & right
        return Selection(self.topology, tuple(sorted(members)))

    def and_(self, other: Selection) -> Selection:
        """Keep sites in both selections, in topology order."""
        return self._combine(other, union=False)

    def or_(self, other: Selection) -> Selection:
        """Keep sites in either selection, once each in topology order."""
        return self._combine(other, union=True)

    def not_(self) -> Selection:
        """Keep all other sites in topology order."""
        excluded = set(self.indices)
        return Selection(
            self.topology, tuple(i for i in range(len(self.topology)) if i not in excluded)
        )


@dataclass(frozen=True)
class RigidTransform:
    """Apply a row position as x @ rotation + translation in nm."""

    rotation: tuple[tuple[float, ...], ...]
    translation: tuple[Quantity, Quantity, Quantity]


@dataclass(frozen=True)
class Alignment:
    """Reproducible fit settings and transforms in frame order."""

    selection: Selection
    reference_frame: int
    transforms: tuple[RigidTransform, ...]
    numpy_version: str
    method: str = "Kabsch"
    weighting: str = "uniform"


def _coordinates(frame: TrajectoryFrame) -> list[list[float]]:
    return [[component.to(nm).value for component in xyz] for xyz in frame.positions]


def check_reference(trace: Trajectory, selection: Selection, reference: int) -> None:
    """Validate the pairing and Cartesian reference before fitting or measuring."""
    if not isinstance(selection, Selection) or selection.topology != trace.atoms:
        raise ValueError("Supply a selection with the same ordered atom identities.")
    if type(reference) is not int or not 0 <= reference < len(trace.frames):
        raise ValueError("Choose a valid zero-based reference frame index.")
    if (
        any(f.image_flags is not None for f in trace.frames)
        and "no_jump" not in trace.transforms
    ):
        raise ValueError("Call unwrap() before alignment or RMSD with image flags.")


def _proper_rotation(np: Any, covariance: Any, *, unique: bool = False) -> Any:
    """Return a row-vector Kabsch rotation, or None for a degenerate fit."""
    u, singular, vt = np.linalg.svd(covariance)
    tolerance = singular[0] * 1e-12
    # Three non-collinear sites span a plane. Rank two already suffices.
    if singular[1] <= tolerance:
        return None
    if np.linalg.det(u @ vt) < 0:
        # If both smaller singular values coincide there is no unique axis to flip.
        if unique and singular[1] - singular[2] <= tolerance:
            return None
        u[:, -1] *= -1
    return u @ vt


def kabsch(trace: Trajectory, selection: Selection, reference: int) -> Trajectory:
    """Fit selected sites with equal weights and move all sites together."""
    check_reference(trace, selection, reference)
    if len(selection.indices) < 3:
        raise ValueError("Select at least three non-collinear atoms for alignment.")
    try:
        np = import_module("numpy")
    except ImportError as exc:
        raise RuntimeError("Install 'kidepolku[mdanalysis]' for NumPy alignment.") from exc

    indices = list(selection.indices)
    target = np.asarray(_coordinates(trace.frames[reference]), dtype=np.float64)[indices]
    target_center = target.mean(axis=0)
    target = target - target_center
    frames = []
    transforms = []
    for frame in trace.frames:
        positions = np.asarray(_coordinates(frame), dtype=np.float64)
        mobile = positions[indices]
        center = mobile.mean(axis=0)
        covariance = (mobile - center).T @ target
        rotation = _proper_rotation(np, covariance)
        if rotation is None:
            raise ValueError(
                f"Frame {frame.index} and reference {reference} have a degenerate fit. "
                "Select non-collinear sites in both frames."
            )
        translation = target_center - center @ rotation
        tx, ty, tz = translation.tolist()
        transforms.append(
            RigidTransform(
                tuple(tuple(row) for row in rotation.tolist()),
                (tx * nm, ty * nm, tz * nm),
            )
        )
        moved = (positions @ rotation + translation).tolist()
        # A fitted Cartesian frame no longer shares the original periodic axes.
        frames.append(
            replace(
                frame,
                positions=tuple((x * nm, y * nm, z * nm) for x, y, z in moved),
                box=None,
                image_flags=None,
            )
        )
    record = Alignment(selection, reference, tuple(transforms), np.__version__)
    return replace(
        trace,
        frames=tuple(frames),
        transforms=(*trace.transforms, "align"),
        alignments=(*trace.alignments, record),
    )
