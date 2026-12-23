"""Small immutable molecular structures and a checked local structure readers."""

from __future__ import annotations

import hashlib
import math
import re
from collections.abc import Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .engine_choice import EngineOption
    from .quantum import QuantumStudy

from .units import Quantity, Unit, UnitError, angstrom, e, g_per_mol, nm


def magnitude(value: Quantity, unit: Unit, field: str) -> float:
    """Read a scalar in the expected unit and explain invalid inputs in context."""
    if not isinstance(value, Quantity):
        raise UnitError(f"{field} needs a unit. Supply a quantity such as 1 * {unit}.")
    try:
        return value.to(unit).value
    except UnitError as exc:
        raise UnitError(f"{field}: {exc}") from exc


@dataclass(frozen=True)
class Atom:
    """A site with an element label, three length coordinates and optional charge."""

    symbol: str
    position: Sequence[Quantity] = field(default_factory=lambda: (0 * nm,) * 3)
    charge: Quantity | None = None
    mass: Quantity | None = None

    def __post_init__(self) -> None:
        if not re.fullmatch(r"[A-Z][a-z]?", self.symbol):
            raise ValueError("Use an element symbol such as H or Na.")
        if len(self.position) != 3:
            raise ValueError(
                "Each atom needs exactly three coordinates (x, y, z) with length units."
            )
        for axis, coord in zip("xyz", self.position, strict=True):
            magnitude(coord, nm, f"{self.symbol} coordinate {axis}")
        object.__setattr__(self, "position", tuple(self.position))
        if (
            self.mass is not None
            and magnitude(self.mass, g_per_mol, "Atomic molar mass") <= 0
        ):
            raise ValueError("Atomic molar mass must be positive in g/mol.")
        if self.charge is not None:
            magnitude(self.charge, e, "Atomic charge")

    def coordinates_nm(self) -> tuple[float, float, float]:
        """Get the Cartesian coordinates in nm for geometry checks."""
        x, y, z = self.position
        return x.to(nm).value, y.to(nm).value, z.to(nm).value


@dataclass(frozen=True)
class Bond:
    """Connectivity between two distinct zero-based atom indices."""

    i: int
    j: int

    def __post_init__(self) -> None:
        if (
            any(type(idx) is not int or idx < 0 for idx in (self.i, self.j))
            or self.i == self.j
        ):
            raise ValueError(
                "Connect two different atoms using nonnegative integer indices."
            )


@dataclass(frozen=True)
class Molecule:
    """An ordered collection of atoms and optional explicit bonds."""

    atoms: Sequence[Atom]
    bonds: Sequence[Bond] = ()
    source_sha256: str | None = None

    def __post_init__(self) -> None:
        if not self.atoms or not all(isinstance(a, Atom) for a in self.atoms):
            raise ValueError("Supply at least one Atom in this molecule.")
        if any(max(b.i, b.j) >= len(self.atoms) for b in self.bonds):
            raise ValueError(
                "A bond points outside the molecule. Count atom indices from zero."
            )
        if self.source_sha256 is not None and not re.fullmatch(
            "[a-f0-9]{64}", self.source_sha256
        ):
            raise ValueError("Use a SHA-256 digest for the structure input.")
        object.__setattr__(self, "atoms", tuple(self.atoms))
        object.__setattr__(self, "bonds", tuple(self.bonds))

    @classmethod
    def from_file(
        cls, path: str | Path, *, unit: Unit = angstrom, record: int | None = None
    ) -> Molecule:
        """Read XYZ or a small 3D MOL, SDF or PDB. SDF record numbers start at one."""
        path = Path(path)
        kind = path.suffix.lstrip(".").lower()
        if kind in ("mol", "sdf", "pdb"):
            from .bio._structure_file import read_structure

            if unit != angstrom:
                raise ValueError("MOL, SDF and PDB input coordinates are in angstrom.")
            return read_structure(path.read_bytes(), kind, record)[0]
        if record is not None:
            raise ValueError("Only SDF supports a record number.")
        return cls.from_xyz(path.read_bytes(), unit=unit)

    @classmethod
    def from_xyz(cls, data: bytes, *, unit: Unit) -> Molecule:
        """Read one in-memory XYZ frame with an explicitly declared unit."""
        magnitude(1 * unit, nm, "XYZ coordinate unit")
        rows = data.decode("utf-8-sig").splitlines()
        if not rows or not rows[0].strip().isdecimal() or int(rows[0]) < 1:
            raise ValueError("Start XYZ with a positive atom count.")
        if (
            len(rows) > 1
            and rows[1].startswith("Kidepolku Studio | unit=nm")
            and unit != nm
        ):
            raise ValueError("This Studio export declares nm. Select nm.")
        count = int(rows[0])
        if len(rows) < count + 2 or any(line.strip() for line in rows[count + 2 :]):
            raise ValueError(
                f"Expected a comment line and exactly {count} atom rows. Supply one XYZ frame."
            )
        atoms = []
        for number, line in enumerate(rows[2 : count + 2], 3):
            parts = line.split()
            if len(parts) != 4:
                raise ValueError(
                    f"XYZ line {number}: expected element x y z. Remove extra columns."
                )
            try:
                position = tuple(float(v) * unit for v in parts[1:])
                atoms.append(Atom(parts[0], position))
            except ValueError as exc:
                raise ValueError(
                    f"XYZ line {number}: check the element and three finite coordinates. {exc}"
                ) from exc
        return cls(atoms, source_sha256=hashlib.sha256(data).hexdigest())

    @classmethod
    def water(cls) -> Molecule:
        """Build an isolated water template with SPC/E-like charges and geometry."""
        angle = math.acos(-1 / 3)
        return cls(
            [
                Atom("O", (0 * nm, 0 * nm, 0 * nm), -0.8476 * e),
                Atom("H", (0.1 * nm, 0 * nm, 0 * nm), 0.4238 * e),
                Atom(
                    "H",
                    (0.1 * math.cos(angle) * nm, 0.1 * math.sin(angle) * nm, 0 * nm),
                    0.4238 * e,
                ),
            ],
            [Bond(0, 1), Bond(0, 2)],
        )

    def engines_for(self, task: str) -> tuple[EngineOption, ...]:
        """Compare local electronic profiles for this molecule as a neutral singlet."""
        from .engine_choice import options

        return options(self, task)

    def quantum(
        self, *, method: str, basis: str | None = None, charge: int, multiplicity: int
    ) -> QuantumStudy:
        """Plan an isolated single point on these nuclei with a total charge number."""
        from .quantum import QuantumStudy

        return QuantumStudy(self, method, basis, charge, multiplicity)

    def with_charges(self, charges: Sequence[Quantity]) -> Molecule:
        """Return a new molecule with one explicitly assigned charge per atom."""
        if len(charges) != len(self.atoms):
            raise ValueError("Provide one charge per atom in XYZ order.")
        return replace(
            self,
            atoms=[replace(a, charge=q) for a, q in zip(self.atoms, charges, strict=True)],
        )

    def anchored_at(self, origin: Sequence[Quantity]) -> Molecule:
        """Translate this molecule so its first atom sits at the requested position."""
        if len(origin) != 3:
            raise ValueError("Provide three lengths to place a molecule.")
        offset = tuple(a - b for a, b in zip(origin, self.atoms[0].position, strict=True))
        moved = [
            replace(
                atom,
                position=tuple(p + d for p, d in zip(atom.position, offset, strict=True)),
            )
            for atom in self.atoms
        ]
        return replace(self, atoms=moved)
