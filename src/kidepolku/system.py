"""Orthorhombic periodic boxes, number densities and short-distance checks."""

from __future__ import annotations

import math
from collections import defaultdict
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from itertools import product

from .molecule import Atom, Molecule, magnitude
from .units import Quantity, e, nm

DEFAULT_DISTANCE = 0.05 * nm


@dataclass(frozen=True)
class Box:
    """A periodic cell with three perpendicular sides."""

    x: Quantity
    y: Quantity
    z: Quantity

    def __post_init__(self) -> None:
        if min(self.lengths_nm) <= 0:
            raise ValueError("All box lengths must be positive. Check the cell dimensions.")

    @classmethod
    def cubic(cls, side: Quantity) -> Box:
        """Build a cubic periodic box, e.g. Box.cubic(3.1 * nm)."""
        return cls(side, side, side)

    @classmethod
    def orthorhombic(cls, x: Quantity, y: Quantity, z: Quantity) -> Box:
        """Build a rectangular periodic box with independent side lengths."""
        return cls(x, y, z)

    @property
    def lengths_nm(self) -> tuple[float, float, float]:
        """Return side lengths in nm in Cartesian order."""
        return (
            magnitude(self.x, nm, "Box x"),
            magnitude(self.y, nm, "Box y"),
            magnitude(self.z, nm, "Box z"),
        )

    @property
    def volume(self) -> Quantity:
        """Return the cell volume in cubic nanometres."""
        return math.prod(self.lengths_nm) * nm**3


@dataclass(frozen=True)
class Inspection:
    """Population, molecular number density, cell volume and known net charge."""

    atoms: int
    molecules: int
    density: Quantity
    volume: Quantity
    total_charge: Quantity | None


@dataclass(frozen=True)
class Overlap:
    """One pair of zero-based global atom indices and their minimum-image distance."""

    i: int
    j: int
    distance: Quantity


@dataclass(frozen=True)
class System:
    """Molecules with explicit positions inside a periodic box."""

    molecules: Sequence[Molecule]
    box: Box

    def __post_init__(self) -> None:
        if not self.molecules or not all(isinstance(m, Molecule) for m in self.molecules):
            raise ValueError("Supply at least one Molecule in the system.")
        object.__setattr__(self, "molecules", tuple(self.molecules))

    @classmethod
    def from_atoms(cls, atoms: Sequence[Atom], box: Box) -> System:
        """Build a monatomic system with one independent particle per molecule."""
        return cls([Molecule([atom]) for atom in atoms], box)

    def atoms(self) -> Iterator[Atom]:
        """Yield atoms in molecule and site order."""
        for molecule in self.molecules:
            yield from molecule.atoms

    def inspect(self) -> Inspection:
        """Count sites and molecules, reporting unknown charge when any charge is absent."""
        charges = [a.charge for a in self.atoms()]
        total = None
        if None not in charges:
            total = math.fsum(q.to(e).value for q in charges if q is not None) * e
        volume = self.box.volume
        count = len(self.molecules)
        return Inspection(len(charges), count, count / volume, volume, total)

    def on_grid(self, shape: tuple[int, int, int]) -> System:
        """Place one molecular anchor per grid cell for a deterministic setup test."""
        if (
            len(shape) != 3
            or any(type(n) is not int or n < 1 for n in shape)
            or math.prod(shape) != len(self.molecules)
        ):
            raise ValueError(
                "Choose three positive grid counts whose product equals the molecule count."
            )
        axes = [
            [((idx + 0.5) * length / n) * nm for idx in range(n)]
            for length, n in zip(self.box.lengths_nm, shape, strict=True)
        ]
        molecules = [
            m.anchored_at(point)
            for m, point in zip(self.molecules, product(*axes), strict=True)
        ]
        return System(molecules, self.box)

    def first_overlap(self, min_distance: Quantity = DEFAULT_DISTANCE) -> Overlap | None:
        """Find the first pair strictly below the cutoff, including periodic neighbors."""
        cutoff = magnitude(min_distance, nm, "Minimum distance")
        if cutoff <= 0:
            raise ValueError("Use a positive minimum distance to screen for overlaps.")
        lengths = self.box.lengths_nm
        # Cell widths are at least the cutoff unless the axis fits a single cell.
        counts = tuple(max(1, math.floor(length / cutoff)) for length in lengths)
        cells: dict[tuple[int, ...], list[tuple[int, tuple[float, ...]]]] = defaultdict(
            list
        )
        for j, atom in enumerate(self.atoms()):
            point = tuple(
                p % length for p, length in zip(atom.coordinates_nm(), lengths, strict=True)
            )
            cell = tuple(
                min(n - 1, math.floor(p / length * n))
                for p, length, n in zip(point, lengths, counts, strict=True)
            )
            neighbors = [
                sorted({(c + d) % n for d in (-1, 0, 1)})
                for c, n in zip(cell, counts, strict=True)
            ]
            for key in product(*neighbors):
                for i, other in cells.get(key, ()):
                    delta = (
                        math.remainder(a - b, length)
                        for a, b, length in zip(point, other, lengths, strict=True)
                    )
                    distance = math.hypot(*delta)
                    # Subtraction can put a pair exactly at the cutoff just below it.
                    if distance < cutoff and not math.isclose(
                        distance, cutoff, rel_tol=1e-12
                    ):
                        return Overlap(i, j, distance * nm)
            cells[cell].append((j, point))
        return None
