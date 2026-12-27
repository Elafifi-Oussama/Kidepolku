"""The engine-neutral description of a classical simulation, in nm, ps, kJ/mol, e and g/mol."""

from __future__ import annotations

import math
from collections import deque
from dataclasses import dataclass, field
from functools import cached_property
from typing import TYPE_CHECKING, Any, Literal

if TYPE_CHECKING:
    from ._native import Native

Ensemble = Literal["NVE", "NVT", "NPT"]
R = 0.00831446261815324
AVOGADRO = 6.02214076e23
# One kJ/(mol nm^3) in MPa.
MPA = 1e27 * 1e3 / AVOGADRO / 1e6
# Coulomb constant in kJ mol^-1 nm e^-2, CODATA 2022.
COULOMB = 138.935457644


@dataclass(frozen=True)
class Site:
    """One atom with its Lennard-Jones parameters and charge."""

    name: str
    element: str
    mass: float
    charge: float
    sigma: float
    epsilon: float
    # Chain, number and name of the residue, such as A:12:LYS. Empty in small molecules.
    residue: str = ""


@dataclass(frozen=True)
class Species:
    """One kind of molecule. A force constant of None means a fixed length or angle.

    bonds are (i, j, length, k), angles (i, j, k, degrees, k) and torsions
    (i, j, k, l, periodicity, phase in degrees, k) with k [1 + cos(n phi - phase)].
    An assembly holds several chains without a bond between them that start in the given
    arrangement. scales are the two 1-4 factors that its force field was made with. notes
    are doubts for the check, each with a short code, the doubt and what to do about it.
    """

    name: str
    sites: tuple[Site, ...]
    shape: tuple[tuple[float, float, float], ...] = field(repr=False)
    bonds: tuple[tuple[int, int, float, float | None], ...] = ()
    angles: tuple[tuple[int, int, int, float, float | None], ...] = ()
    torsions: tuple[tuple[int, int, int, int, int, float, float], ...] = ()
    impropers: tuple[tuple[int, int, int, int, int, float, float], ...] = ()
    source: str = "Written in the study"
    assembly: bool = False
    scales: tuple[float, float] | None = None
    notes: tuple[tuple[str, str, str], ...] = ()

    @property
    def mass(self) -> float:
        """Return the molar mass."""
        return math.fsum(s.mass for s in self.sites)

    @property
    def charge(self) -> float:
        """Return the net charge."""
        return math.fsum(s.charge for s in self.sites)

    def constraints(self) -> tuple[tuple[int, int, float], ...]:
        """List fixed distances. A fixed angle fixes the distance between its ends."""
        return self._constraints

    # Both lists are asked for many times and a protein has thousands of atoms.
    @cached_property
    def _constraints(self) -> tuple[tuple[int, int, float], ...]:
        rigid = {frozenset((i, j)): r for i, j, r, k in self.bonds if k is None}
        rows = [(i, j, r) for i, j, r, k in self.bonds if k is None]
        for i, j, k, degrees, force in self.angles:
            if force is not None:
                continue
            a, b = rigid.get(frozenset((i, j))), rigid.get(frozenset((j, k)))
            if a is None or b is None:
                raise ValueError(
                    f"{self.name}: a fixed angle needs both of its bonds fixed as well."
                )
            c = math.sqrt(a * a + b * b - 2 * a * b * math.cos(math.radians(degrees)))
            rows.append((i, k, c))
        return tuple(rows)

    def separations(self) -> dict[tuple[int, int], int]:
        """Return pairs one, two or three bonds apart, by the shortest path. Do not change it."""
        return self._separations

    @cached_property
    def _separations(self) -> dict[tuple[int, int], int]:
        near: dict[int, set[int]] = {i: set() for i in range(len(self.sites))}
        for i, j, *_ in self.bonds:
            near[i].add(j)
            near[j].add(i)
        found: dict[tuple[int, int], int] = {}
        for start in near:
            depth = {start: 0}
            queue = deque([start])
            while queue:
                here = queue.popleft()
                if depth[here] == 3:
                    continue
                for other in near[here]:
                    if other not in depth:
                        depth[other] = depth[here] + 1
                        queue.append(other)
            found |= {(start, i): d for i, d in depth.items() if start < i}
        return found

    def groups(self) -> tuple[tuple[int, ...], ...]:
        """Return sets of atoms joined by bonds."""
        parent = list(range(len(self.sites)))

        def root(i: int) -> int:
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i

        for i, j, *_ in self.bonds:
            parent[root(i)] = root(j)
        sets: dict[int, list[int]] = {}
        for i in range(len(self.sites)):
            sets.setdefault(root(i), []).append(i)
        return tuple(tuple(v) for v in sets.values())

    def backbone(self) -> tuple[int, ...]:
        """Return N, CA and C of every residue. Molecules without residues have none."""
        return tuple(
            i for i, s in enumerate(self.sites) if s.residue and s.name in ("N", "CA", "C")
        )

    @property
    def water_like(self) -> bool:
        """Report a rigid three-site molecule with two equal bonds."""
        fixed = self.constraints()
        return (
            len(self.sites) == 3
            and len(fixed) == 3
            and len(self.bonds) == 2
            and math.isclose(self.bonds[0][2], self.bonds[1][2], rel_tol=1e-12)
            and self.angles[0][1] == 0
        )


@dataclass(frozen=True)
class Interactions:
    """How non-bonded pairs are treated. Nothing here is left to an engine default."""

    cutoff: float
    shift: bool
    tail: bool
    pme: bool
    accuracy: float
    mixing: Literal["Lorentz-Berthelot", "geometric"]
    lj14: float
    q14: float

    def pair(self, a: Site, b: Site) -> tuple[float, float]:
        """Mix sigma and epsilon of two atoms."""
        epsilon = math.sqrt(a.epsilon * b.epsilon)
        if self.mixing == "geometric":
            return math.sqrt(a.sigma * b.sigma), epsilon
        return (a.sigma + b.sigma) / 2, epsilon


@dataclass(frozen=True)
class Stage:
    """One part of the run with fixed conditions. None leaves the choice of a named default."""

    name: str
    ensemble: Ensemble
    steps: int
    temperature: float
    pressure: float | None
    thermostat: str | None
    barostat: str | None
    tau_t: float
    tau_p: float


@dataclass(frozen=True)
class Setup:
    """Everything that a translator needs. Positions list whole molecules in order."""

    contents: tuple[tuple[Species, int], ...]
    box: tuple[float, float, float]
    positions: Any = field(repr=False)
    velocities: Any = field(repr=False)
    interactions: Interactions
    minimize: int
    stages: tuple[Stage, ...]
    timestep: float
    seed: int
    stride: int
    frame_stride: int
    cores: int
    native: tuple[Native, ...] = ()

    def lines_for(self, engine: str, stage: str | None = None) -> list[Native]:
        """Return the native blocks of one engine, for one stage or for the whole study."""
        found = [n for n in self.native if n.engine == engine]
        return found if stage is None else [n for n in found if n.stage == stage]

    @property
    def sites(self) -> list[Site]:
        """List every atom in order."""
        return [s for kind, n in self.contents for _ in range(n) for s in kind.sites]

    @property
    def molecules(self) -> list[tuple[Species, int]]:
        """List every molecule with the index of its first atom."""
        rows, first = [], 0
        for kind, n in self.contents:
            for _ in range(n):
                rows.append((kind, first))
                first += len(kind.sites)
        return rows

    @property
    def atoms(self) -> int:
        """Count the atoms."""
        return sum(len(kind.sites) * n for kind, n in self.contents)

    @property
    def fixed(self) -> int:
        """Count the fixed distances."""
        return sum(len(kind.constraints()) * n for kind, n in self.contents)

    @property
    def degrees(self) -> int:
        """Count kinetic modes after constraints and the motion of the centre of mass."""
        return 3 * self.atoms - self.fixed - 3

    @property
    def mass(self) -> float:
        """Return the molar mass of the whole cell."""
        return math.fsum(kind.mass * n for kind, n in self.contents)

    @property
    def charged(self) -> bool:
        """Report any nonzero partial charge."""
        return any(s.charge for kind, _ in self.contents for s in kind.sites)

    def density(self, volume: float) -> float:
        """Convert a cell volume in nm^3 to g/cm^3."""
        return self.mass / AVOGADRO / volume * 1e21

    def types(self) -> list[Site]:
        """List distinct Lennard-Jones types in order of first appearance."""
        seen: dict[tuple[object, ...], Site] = {}
        for kind, _ in self.contents:
            for s in kind.sites:
                seen.setdefault(type_key(s), s)
        return list(seen.values())


def type_key(site: Site) -> tuple[object, ...]:
    """Identify a Lennard-Jones type. Charges are kept for each atom."""
    return (site.element, site.mass, site.sigma, site.epsilon)


def check_species(kind: Species) -> None:
    """Refuse a molecule whose tables contradict each other or its coordinates."""
    n = len(kind.sites)
    names = [f"{s.residue}:{s.name}" if s.residue else s.name for s in kind.sites]
    if len(set(names)) != n:
        raise ValueError(f"{kind.name}: every atom needs its own name.")
    for s in kind.sites:
        if s.mass <= 0:
            raise ValueError(f"{kind.name} {s.name}: the mass must be positive.")
        if s.sigma < 0 or s.epsilon < 0 or (s.epsilon > 0 and s.sigma == 0):
            raise ValueError(f"{kind.name} {s.name}: check sigma and epsilon.")
    pairs = {frozenset(b[:2]) for b in kind.bonds}
    if len(pairs) != len(kind.bonds):
        raise ValueError(f"{kind.name}: a bond appears twice.")
    if len(kind.groups()) != 1 and not kind.assembly:
        raise ValueError(
            f"{kind.name}: some atoms have no bond to the rest. Write them as another molecule."
        )
    for i, j, length, k in kind.bonds:
        if length <= 0 or (k is not None and k < 0):
            raise ValueError(f"{kind.name}: check the bond {names[i]} {names[j]}.")
    for angle in kind.angles:
        i, j, k = angle[:3]
        if frozenset((i, j)) not in pairs or frozenset((j, k)) not in pairs:
            raise ValueError(
                f"{kind.name}: the angle {names[i]} {names[j]} {names[k]} needs both bonds."
            )
        if not 0 < angle[3] <= 180:
            raise ValueError(f"{kind.name}: angles lie between 0 and 180 degrees.")
    for torsion in kind.torsions:
        chain = torsion[:4]
        if any(frozenset(p) not in pairs for p in zip(chain, chain[1:], strict=False)):
            raise ValueError(
                f"{kind.name}: the dihedral {' '.join(names[i] for i in chain)} does not "
                "follow the bonds. Use impropers for other sets of four atoms."
            )
    for i, j, distance in kind.constraints():
        found = math.dist(kind.shape[i], kind.shape[j])
        if abs(found - distance) > 1e-3 * distance:
            raise ValueError(
                f"{kind.name}: {names[i]} {names[j]} is fixed at {distance:.5g} nm, but the "
                f"coordinates give {found:.5g} nm."
            )
    if _touching(kind.shape, 0.02):
        raise ValueError(f"{kind.name}: two atoms are closer than 0.02 nm.")


def _touching(points: tuple[tuple[float, float, float], ...], reach: float) -> bool:
    """Find any two points within reach. Sorted along x, only a few pairs are measured."""
    row = sorted(points)
    for i, a in enumerate(row):
        for j in range(i + 1, len(row)):
            if row[j][0] - a[0] >= reach:
                break
            if math.dist(a, row[j]) < reach:
                return True
    return False
