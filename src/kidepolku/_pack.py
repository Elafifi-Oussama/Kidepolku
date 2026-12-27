"""Put molecules into a box without close contacts. No energy is used, so every engine agrees."""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any

from ._blocks import StudyError
from ._setup import Species


def extent(shape: Sequence[tuple[float, float, float]]) -> float:
    """Return the diameter of the sphere around the centre that holds every atom, in nm."""
    centre = [math.fsum(p[i] for p in shape) / len(shape) for i in range(3)]
    return 2 * max(math.dist(p, centre) for p in shape)


def side_for(diameter: float, padding: float) -> float:
    """Return the edge of a cubic box that leaves padding around a turning molecule, in nm."""
    return diameter + 2 * padding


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
    """Put molecules on an even grid, mixed at random and turned to avoid close contacts."""
    draw = np.random.default_rng(seed)
    total = sum(n for _, n in contents)
    side = np.array(box)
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
    placed, left = _loosen(np, contents, np.concatenate(done), side)
    if left > 0.06:
        raise StudyError(
            f"density: molecules still overlap by {left:.2g} nm after spreading them. Start "
            "with a larger box and let an NPT stage compress it, or give coordinates."
        )
    return placed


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
    np: Any, contents: Sequence[tuple[Species, int]], x: Any, side: Any
) -> tuple[Any, float]:
    """Push and turn whole molecules until no two atoms are too close.

    Charges without a repulsive core, such as the hydrogen of most water models, make a
    close contact a trap for every minimizer. This step uses sizes only, no energy, so all
    engines get the same start. It returns the positions and the largest overlap left.
    """
    every = [s for kind, n in contents for _ in range(n) for s in kind.sites]
    # A hydrogen bond may stay as short as 0.18 nm. Two hydrogens keep 0.17 nm.
    light = np.array([s.element == "H" or s.epsilon == 0 for s in every])
    radius = np.where(light, 0.055, [0.42 * s.sigma for s in every])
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
            first, second = _close(np, x, owner, side, reach)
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
