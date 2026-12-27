"""Put molecules into a box without close contacts. No energy is used, so every engine agrees."""

from __future__ import annotations

import itertools
import math
from collections.abc import Callable, Sequence
from importlib import import_module
from typing import Any

from ._blocks import StudyError
from ._cells import pairs
from ._setup import Species

_WIDE = 1.2  # nm. A molecule of this diameter does not fit between those of a liquid.
_LARGEST_OVERLAP = 0.06  # nm that a minimization removes without trouble
_PROBE = 0.14  # nm, the radius of a water molecule
_TOO_FULL = (
    "density: molecules still overlap by {:.2g} nm after spreading them. Start with a larger "
    "box and let an NPT stage compress it, or give coordinates."
)


def extent(shape: Sequence[tuple[float, float, float]]) -> float:
    """Return the diameter of the sphere around the centre that holds every atom, in nm."""
    centre = [math.fsum(p[i] for p in shape) / len(shape) for i in range(3)]
    return 2 * max(math.dist(p, centre) for p in shape)


def side_for(diameter: float, padding: float) -> float:
    """Return the edge of a cubic box that leaves padding around a turning molecule, in nm."""
    return diameter + 2 * padding


def taken_volume(contents: Sequence[tuple[Species, int]]) -> float:
    """Return the volume in nm3 that these molecules take from the water around them.

    It is the space within 0.61 sigma of any atom, counted on a fine grid. In TIP3P water at
    300 K and 1 bar this gives 5.69 nm3 for crambin and 10.52 nm3 for ubiquitin. Boxes that
    were free to change for 60 ps gave 5.79 and 10.76. One water molecule takes 1 / 32.9 nm3
    there. Water comes very close to an ion, so a single charged atom counts as one water.
    """
    np = import_module("numpy")
    total = 0.0
    for kind, n in contents:
        if len(kind.sites) == 1 and kind.sites[0].charge:
            total += 0.030 * n
            continue
        points = np.array(kind.shape)
        radii = np.array([0.61 * s.sigma if s.epsilon else 0.0 for s in kind.sites])
        edge = float(radii.max())
        room = _Room(
            np,
            np.ptp(points, axis=0) + 2 * edge + 0.1,
            0.05 if len(points) > 200 else 0.02,
        )
        room.fill(points - points.min(axis=0) + edge + 0.05, radii)
        total += n * float((~room.free).sum() * room.step.prod())
    return total


def _rotations(np: Any, draw: Any, count: int) -> Any:
    """Return uniformly distributed rotation matrices from random unit quaternions."""
    q = draw.normal(size=(count, 4))
    w, x, y, z = (q / np.linalg.norm(q, axis=1)[:, None]).T
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
        ]
    ).transpose(2, 0, 1)


def place(
    np: Any, contents: Sequence[tuple[Species, int]], box: tuple[float, ...], seed: int
) -> Any:
    """Return starting positions of whole molecules in nm, without close contacts.

    Molecules of similar size share an even grid. Around a protein, or where the grid
    fails because of a large molecule, the large ones come first and the others fill the
    space that is left. The first large one keeps its orientation in the centre of the box.
    """
    side = np.array(box)
    wide = [extent(kind.shape) > _WIDE for kind, _ in contents]
    if not any(w and kind.assembly for w, (kind, _) in zip(wide, contents, strict=True)):
        placed, left = _even(np, contents, side, seed)
        if left <= _LARGEST_OVERLAP:
            return placed
        if not any(wide):
            raise StudyError(_TOO_FULL.format(left))
    return _around(np, contents, wide, side, seed)


def _even(
    np: Any, contents: Sequence[tuple[Species, int]], side: Any, seed: int
) -> tuple[Any, float]:
    """Put molecules on an even grid, mixed at random and turned to avoid close contacts."""
    draw = np.random.default_rng(seed)
    total = sum(n for _, n in contents)
    spacing = (side.prod() / total) ** (1 / 3)
    cells = np.maximum(1, np.floor(side / spacing)).astype(int)
    while cells.prod() < total:
        cells[np.argmax(side / cells)] += 1
    # Spread empty cells through the grid instead of leaving a gap at its end.
    chosen = np.arange(total) * cells.prod() // total
    centres = (np.stack(np.unravel_index(chosen, tuple(cells)), 1) + 0.5) * side / cells
    centres = centres[draw.permutation(total)]
    shapes = []
    for kind, n in contents:
        points = np.array(kind.shape)
        shapes += [points - points.mean(axis=0)] * n
    reach = [float(np.linalg.norm(s, axis=1).max()) for s in shapes]
    done: list[Any] = []
    widest = max(reach)
    for m, points in enumerate(shapes):
        tries = 1 if len(points) == 1 else 24
        turned = np.einsum("tij,aj->tai", _rotations(np, draw, tries), points) + centres[m]
        if m:
            gap = centres[:m] - centres[m]
            gap -= side * np.rint(gap / side)
            near = np.flatnonzero((gap**2).sum(1) < (reach[m] + widest + 0.35) ** 2)
        if m and len(near):
            others = np.concatenate([done[i] for i in near])
            d = turned[:, :, None, :] - others[None, None]
            d -= side * np.rint(d / side)
            closest = np.sqrt((d * d).sum(-1)).min(axis=(1, 2))
            best = int(closest.argmax())
        else:
            best = 0
        done.append(turned[best])
    return _loosen(np, contents, np.concatenate(done), side)


class _Room:
    """The free part of a periodic box, on a grid of points at most step apart."""

    def __init__(self, np: Any, side: Any, step: float = 0.08) -> None:
        self.np, self.side = np, side
        step = max(step, (float(side.prod()) / 3e7) ** (1 / 3))  # at most 30 MB
        self.cells = np.ceil(side / step).astype(int)
        self.step = side / self.cells
        self.free = np.ones(tuple(self.cells), dtype=bool)

    def fill(self, points: Any, radii: Any) -> None:
        """Take the space within its radius of every point."""
        np = self.np
        for radius in np.unique(radii):
            most = np.ceil(radius / self.step).astype(int)
            block = np.stack(
                np.meshgrid(*(np.arange(-m, m + 1) for m in most), indexing="ij"), -1
            ).reshape(-1, 3)
            chosen = points[radii == radius]
            for part in np.array_split(chosen, len(chosen) * len(block) // 2_000_000 + 1):
                spots = np.rint(part / self.step).astype(int)[:, None] + block
                away = spots * self.step - part[:, None]
                spots = spots[(away * away).sum(-1) < radius**2] % self.cells
                self.free[tuple(spots.T)] = False

    def at(self, points: Any) -> Any:
        """Tell for every point whether the nearest grid point is free."""
        spots = self.np.rint(points / self.step).astype(int) % self.cells
        return self.free[tuple(self.np.moveaxis(spots, -1, 0))]

    def close_pockets(self) -> None:
        """Take every free region that is cut off and smaller than a tenth of the largest."""
        np = self.np
        free = self.free.ravel()
        region = np.zeros(len(free), dtype=np.int32)
        sizes = [0]
        while (left := free & (region == 0)).any():
            front, number = left.nonzero()[0][:1], len(sizes)
            region[front], size = number, 0
            while len(front):
                size += len(front)
                here = np.stack(np.unravel_index(front, self.free.shape))
                found = []
                for axis, step in itertools.product(range(3), (-1, 1)):
                    there = here.copy()
                    there[axis] = (there[axis] + step) % self.cells[axis]
                    spots = np.ravel_multi_index(tuple(there), self.free.shape)
                    spots = spots[free[spots] & (region[spots] == 0)]
                    region[spots] = number
                    found.append(spots)
                front = np.unique(np.concatenate(found))
            sizes.append(size)
        keep = np.array(sizes) >= max(1, 0.1 * max(sizes))
        self.free = keep[region].reshape(self.free.shape)


def _around(
    np: Any,
    contents: Sequence[tuple[Species, int]],
    wide: Sequence[bool],
    side: Any,
    seed: int,
) -> Any:
    """Put the wide molecules first and fill the space between them with the others.

    An atom of a small molecule starts at least 0.42 of its sigma plus 0.14 nm from the atoms
    of a large one, about 0.28 nm for oxygen and carbon, and 0.19 nm from hydrogen. Space that
    a water molecule cannot reach from outside at this distance is a closed pocket. It stays
    empty, because nothing could enter or leave it during a simulation.
    """
    needed, volume = taken_volume(contents), float(side.prod())
    if needed > 1.15 * volume:
        raise StudyError(
            f"box: these molecules need about {needed:.3g} nm3, but the box has {volume:.3g} "
            "nm3. Use a larger box or fewer of the small molecules."
        )
    draw = np.random.default_rng(seed)
    shapes = [np.array(k.shape) - np.array(k.shape).mean(axis=0) for k, _ in contents]
    radii = [_sizes(np, kind)[1] + _PROBE for kind, _ in contents]
    reach = [float(np.linalg.norm(s, axis=1).max()) for s in shapes]
    done: list[list[Any]] = [[] for _ in contents]
    room, apart = _Room(np, side), _Room(np, side)
    order = sorted(range(len(contents)), key=lambda i: -reach[i])
    large = [i for i in order if wide[i] for _ in range(contents[i][1])]
    centres = _spread(np, draw, len(large), side)
    for m, (i, centre) in enumerate(zip(large, centres, strict=True)):
        points = _best_turn(np, draw, apart, shapes[i], radii[i], centre, m == 0)
        if points is None:
            raise StudyError(
                f"box: {contents[i][0].name} is {2 * reach[i]:.2g} nm wide and does not fit "
                f"{'beside its own images' if m == 0 else 'beside the others'}. Use a larger box."
            )
        done[i].append(points[None])
        apart.fill(points, radii[i] + 0.1)
        room.fill(points, radii[i])
    room.close_pockets()
    # The most numerous molecule is the solvent. Others that are larger than water look for
    # their own place. The rest, and those that found none, share a grid as dense as needed.
    rest = [0] * len(contents)
    small = [i for i in order if not wide[i]]
    solvent = max(small, key=lambda i: contents[i][1], default=None)
    for i in small:
        if i == solvent or 2 * reach[i] < 0.45:
            rest[i] = contents[i][1]
        else:
            for _ in range(contents[i][1]):
                points = _insert(np, draw, room, shapes[i])
                if points is None:
                    break
                done[i].append(points[None])
                room.fill(points, radii[i])
            rest[i] = contents[i][1] - len(done[i])
    total = sum(rest)
    if total:
        sites = _grid(np, room, total, side)
        sites = sites[draw.permutation(total)]
        first = 0
        for i, n in enumerate(rest):
            turned = np.einsum("tij,aj->tai", _rotations(np, draw, n), shapes[i])
            done[i].append(turned + sites[first : first + n, None])
            first += n
    x = np.concatenate([part.reshape(-1, 3) for parts in done for part in parts])
    held = np.repeat(wide, [n for _, n in contents])
    x, left = _loosen(np, contents, x, side, held, _near)
    if left > _LARGEST_OVERLAP:
        raise StudyError(_TOO_FULL.format(left))
    return x


def _spread(np: Any, draw: Any, count: int, side: Any) -> Any:
    """Return points far from each other in the periodic box. The first is its centre."""
    points = np.tile(side / 2, (count, 1))

    def farthest(others: Any, trials: Any) -> tuple[Any, float]:
        gap = trials[:, None] - others[None]
        gap -= side * np.rint(gap / side)
        nearest = (gap * gap).sum(-1).min(axis=1)
        return trials[nearest.argmax()], float(nearest.max())

    for m in range(1, count):
        points[m] = farthest(points[:m], draw.random((500, 3)) * side)[0]
    for turn in range(12 if count > 1 else 0):
        for m in range(1, count):
            others = np.delete(points, m, axis=0)
            near = points[m] + draw.normal(size=(200, 3)) * side * 0.2 * 0.7**turn
            points[m] = farthest(others, np.concatenate([points[m : m + 1], near]))[0]
    return points % side


def _best_turn(
    np: Any, draw: Any, room: _Room, shape: Any, radii: Any, centre: Any, first: bool
) -> Any:
    """Turn a large molecule until it touches nothing. The first keeps its orientation."""
    turns = _rotations(np, draw, 60)
    if first:
        turns[0] = np.eye(3)
    for turn in turns:
        points = shape @ turn.T + centre
        if not room.at(points).all():
            continue
        # Contacts through the edge of the box are contacts with the images of the molecule.
        for i, j, r2 in pairs(np, points, room.side, 2 * float(radii.max())):
            inside = ((points[i] - points[j]) ** 2).sum(1)
            if (inside > r2 + 1e-6).any():
                break
        else:
            return points
    return None


def _insert(np: Any, draw: Any, room: _Room, shape: Any) -> Any:
    """Find a free place for one molecule of medium size, or return None."""
    for trials in (16, 128, 1024):
        centres = draw.random((trials, 3)) * room.side
        points = np.einsum("tij,aj->tai", _rotations(np, draw, trials), shape)
        points += centres[:, None]
        good = room.at(points).all(axis=1)
        if good.any():
            return points[good.argmax()]
    return None


def _grid(np: Any, room: _Room, count: int, side: Any) -> Any:
    """Return free points of an even grid that is just dense enough."""
    volume = float(room.free.mean() * side.prod())
    spacing = 1.1 * (volume / count) ** (1 / 3)
    while spacing > 0.2:
        cells = np.maximum(1, np.floor(side / spacing)).astype(int)
        points = (np.stack(np.unravel_index(np.arange(cells.prod()), cells), 1) + 0.5) * (
            side / cells
        )
        points = points[room.at(points)]
        if len(points) >= count:
            return points[np.arange(count) * len(points) // count]
        spacing *= 0.99
    raise StudyError(
        f"box: {count} small molecules do not fit into the {volume:.3g} nm3 that the large "
        "ones leave free. Use fewer or a larger box."
    )


def _near(np: Any, x: Any, owner: Any, side: Any, reach: float) -> tuple[Any, Any]:
    """Do the same as _close in less time. The order of the pairs differs."""
    found = [np.stack([i, j]) for i, j, _ in pairs(np, x, side, reach)]
    i, j = np.concatenate([np.zeros((2, 0), dtype=int), *found], axis=1)
    keep = owner[i] != owner[j]
    return i[keep], j[keep]


def _sizes(np: Any, kind: Species) -> tuple[Any, Any]:
    """Return which atoms are light and how close others may come, as a radius in nm."""
    # A hydrogen bond may stay as short as 0.18 nm. Two hydrogens keep 0.17 nm.
    light = np.array([s.element == "H" or s.epsilon == 0 for s in kind.sites])
    return light, np.where(light, 0.055, [0.42 * s.sigma for s in kind.sites])


def _close(np: Any, x: Any, owner: Any, side: Any, reach: float) -> tuple[Any, Any]:
    """Return every pair of atoms of different molecules that is closer than reach."""
    cells = np.floor(side / reach).astype(int)
    if (cells < 3).any():
        if len(x) > 6000:
            raise StudyError("box: one side is too short for this many atoms.")
        i, j = np.triu_indices(len(x), 1)
    else:
        place = np.floor((x / side % 1.0) * cells).astype(int) % cells
        flat = np.ravel_multi_index(place.T, tuple(cells))
        order = np.argsort(flat, kind="stable")
        count = np.bincount(flat, minlength=int(cells.prod()))
        start = np.cumsum(count) - count
        table = np.full((len(count), int(count.max())), -1)
        table[flat[order], np.arange(len(x)) - start[flat[order]]] = order
        home = np.stack(np.unravel_index(np.arange(len(count)), tuple(cells)), 1)
        found = []
        for shift in np.ndindex(3, 3, 3):
            step = np.array(shift) - 1
            if tuple(step) < (0, 0, 0):
                continue  # The other half of the neighbours.
            other = np.ravel_multi_index(((home + step) % cells).T, tuple(cells))
            a = np.broadcast_to(table[:, :, None], (*table.shape, table.shape[1]))
            b = np.broadcast_to(table[other][:, None, :], a.shape)
            keep = (a >= 0) & (b >= 0) & ((a < b) if not step.any() else True)
            found.append((a[keep], b[keep]))
        i, j = (np.concatenate(part) for part in zip(*found, strict=True))
    keep = owner[i] != owner[j]
    i, j = i[keep], j[keep]
    gap = x[i] - x[j]
    gap -= side * np.rint(gap / side)
    near = (gap * gap).sum(1) < reach**2
    return i[near], j[near]


def _loosen(
    np: Any,
    contents: Sequence[tuple[Species, int]],
    x: Any,
    side: Any,
    held: Any = None,
    find: Callable[..., tuple[Any, Any]] = _close,
) -> tuple[Any, float]:
    """Push and turn whole molecules until no two atoms are too close.

    Charges without a repulsive core, such as the hydrogen of most water models, make a
    close contact a trap for every minimizer. This step uses sizes only, no energy, so all
    engines get the same start. It returns the positions and the largest overlap left.
    held marks molecules that stay where they are.
    """
    sizes = [_sizes(np, kind) for kind, _ in contents]
    copies = [n for _, n in contents]
    light, radius = (
        np.concatenate([np.tile(s[i], n) for s, n in zip(sizes, copies, strict=True)])
        for i in range(2)
    )
    lengths = [len(kind.sites) for kind, n in contents for _ in range(n)]
    owner = np.repeat(np.arange(len(lengths)), lengths)
    number = len(lengths)

    def total(index: Any, values: Any) -> Any:
        return np.stack([np.bincount(index, v, number) for v in values.T], 1)

    share = np.array(lengths)[:, None]
    reach = max(2 * float(radius.max()), 0.17) + 0.08
    left = 0.0
    x = x.copy()
    for step in range(240):
        if step % 8 == 0:
            first, second = find(np, x, owner, side, reach)
            wanted = radius[first] + radius[second]
            wanted = np.where(light[first] & light[second], 0.17, wanted)
        gap = x[first] - x[second]
        gap -= side * np.rint(gap / side)
        distance = np.sqrt((gap * gap).sum(1))
        over = wanted - distance
        left = float(over.max(initial=0.0))
        touching = over > 0
        if left < 0.004 and step % 8 == 0:
            break
        i, j = first[touching], second[touching]
        push = (
            0.5 * over[touching, None] * gap[touching] / (distance[touching, None] + 1e-9)
        )
        atoms, pushes = np.concatenate([i, j]), np.concatenate([push, -push])
        mine = owner[atoms]
        centre = total(owner, x) / share
        lever = x[atoms] - centre[mine]
        contacts = np.maximum(1, np.bincount(mine, minlength=number))[:, None]
        move = total(mine, pushes) / contacts
        inertia = total(mine, (lever * lever).sum(1)[:, None]) + 1e-3 * contacts
        turn = total(mine, np.cross(lever, pushes)) / inertia
        if held is not None:
            move[held], turn[held] = 0, 0
        angle = np.sqrt((turn * turn).sum(1))[:, None]
        turn *= np.minimum(1, 0.3 / (angle + 1e-12))
        angle = np.minimum(angle, 0.3)
        axis = (turn / (angle + 1e-12))[owner]
        cosine, sine = np.cos(angle)[owner], np.sin(angle)[owner]
        arm = x - centre[owner]
        along = (axis * arm).sum(1)[:, None] * axis
        arm = arm * cosine + np.cross(axis, arm) * sine + along * (1 - cosine)
        x = centre[owner] + 1.6 * move[owner] + arm
    return x, left
