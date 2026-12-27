"""An independent energy of the starting structure, used to verify every translation.

It shares no code with an engine or a translator. Lennard-Jones pairs are summed directly
in double precision and charges with a converged Ewald sum. The time grows a little faster
than the number of atoms.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from importlib import import_module
from typing import Any

from ._cells import pairs
from ._setup import COULOMB, Setup, Site, type_key

TERMS = ("bonds", "angles", "torsions", "lennard-jones", "coulomb")
MAX_ATOMS = 100_000
_WIDTH = 4.6  # erfc(4.6) and exp(-4.6^2) are below 1e-9


def _torsion(np: Any, x: Any, rows: Any) -> Any:
    a, b, c, d = (x[:, [r[i] for r in rows]] for i in range(4))
    b1, b2, b3 = b - a, c - b, d - c
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    length = np.linalg.norm(b2, axis=-1)
    return np.arctan2(length * (b1 * n2).sum(-1), (n1 * n2).sum(-1))


def energies(setup: Setup) -> dict[str, float]:
    """Return each part of the potential energy in kJ/mol of simulation cells."""
    np = import_module("numpy")
    x, first = setup.positions, 0
    total = dict.fromkeys(TERMS, 0.0)
    for kind, n in setup.contents:
        size = len(kind.sites)
        mol = x[first : first + n * size].reshape(n, size, 3)
        first += n * size
        for i, j, r0, k in kind.bonds:
            if k is not None:
                r = np.linalg.norm(mol[:, i] - mol[:, j], axis=1)
                total["bonds"] += float((0.5 * k * (r - r0) ** 2).sum())
        for i, j, end, degrees, k in kind.angles:
            if k is not None:
                a, b = mol[:, i] - mol[:, j], mol[:, end] - mol[:, j]
                cosine = (a * b).sum(1)
                cosine /= np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)
                th = np.arccos(np.clip(cosine, -1, 1))
                total["angles"] += float(
                    (0.5 * k * (th - math.radians(degrees)) ** 2).sum()
                )
        rows = kind.torsions + kind.impropers
        if rows:
            phi = _torsion(np, mol, rows)
            multiple = np.array([r[4] for r in rows])
            phase = np.radians([r[5] for r in rows])
            k = np.array([r[6] for r in rows])
            total["torsions"] += float((k * (1 + np.cos(multiple * phi - phase))).sum())
    lj, coulomb = _pairs(np, setup)
    total["lennard-jones"] = lj + tail(setup)
    total["coulomb"] = coulomb
    return total


def tail(setup: Setup) -> float:
    """Return the usual correction for attraction and repulsion beyond the cutoff."""
    f = setup.interactions
    if not f.tail:
        return 0.0
    counts: dict[tuple[object, ...], int] = {}
    for kind, n in setup.contents:
        for s in kind.sites:
            counts[type_key(s)] = counts.get(type_key(s), 0) + n
    kinds = setup.types()
    rc, volume = f.cutoff, math.prod(setup.box)
    total = 0.0
    for a in kinds:
        for b in kinds:
            sigma, epsilon = f.pair(a, b)
            number = counts[type_key(a)] * counts[type_key(b)]
            total += number * epsilon * (sigma**12 / (9 * rc**9) - sigma**6 / (3 * rc**3))
    return 8 * math.pi * total / volume


def _pairs(np: Any, setup: Setup) -> tuple[float, float]:
    f, n = setup.interactions, setup.atoms
    if n > MAX_ATOMS:
        raise ValueError(f"The reference energy is limited to {MAX_ATOMS} atoms.")
    x, side = np.asarray(setup.positions), np.array(setup.box)
    if f.cutoff > side.min() / 2:
        raise ValueError("The cutoff is longer than half of the shortest side.")
    types = setup.types()
    order = {type_key(s): i for i, s in enumerate(types)}
    q = _per_atom(np, setup, lambda s: s.charge)
    kind = _per_atom(np, setup, lambda s: order[type_key(s)])
    mixed = np.array([[f.pair(a, b) for b in types] for a in types])
    sigma6, epsilon = mixed[..., 0] ** 6, mixed[..., 1]
    edge = sigma6 / f.cutoff**6
    offset = 4 * epsilon * edge * (edge - 1) if f.shift else np.zeros_like(epsilon)
    reach = f.cutoff
    if f.pme:
        # A longer reach moves work from the wave vectors to the pairs. This is the balance
        # of both times. The result does not depend on it.
        reach = max(reach, 0.41 * float(side.prod()) ** (1 / 6))
        reach = min(reach, float(side.min()) / 2)
    # The splitting parameter makes both Ewald sums converge to about 1e-9.
    alpha = _WIDTH / reach
    (i, j, r), (near_i, near_j, near) = _bonded_pairs(np, setup, x, side)
    lj = coulomb = 0.0
    if len(near):
        sigma, eps = mixed[kind[near_i], kind[near_j]].T
        s6 = (sigma / near) ** 6
        lj += f.lj14 * float((4 * eps * s6 * (s6 - 1)).sum())
        inside = _each(np, math.erf, alpha * near)
        coulomb += float((q[near_i] * q[near_j] * (f.q14 - inside) / near).sum())
    # Pairs up to three bonds apart are counted above only, never with the others.
    hidden = np.sort(np.concatenate([i * n + j, near_i * n + near_j]))
    longest = max(r.max(initial=0), near.max(initial=0)) ** 2 * (1 + 1e-9)
    table = _erfc_table(np)
    for a, b, r2 in pairs(np, x, side, reach, split=2):
        keep = np.ones(len(r2), dtype=bool)
        if len(hidden):
            check = np.flatnonzero(r2 <= longest)
            key = np.minimum(a[check], b[check]) * n + np.maximum(a[check], b[check])
            spot = np.minimum(np.searchsorted(hidden, key), len(hidden) - 1)
            keep[check[hidden[spot] == key]] = False
        a, b, r2 = a[keep], b[keep], r2[keep]
        ka, kb = kind[a], kind[b]
        use = np.flatnonzero((r2 < f.cutoff**2) & (epsilon[ka, kb] > 0))
        ka, kb = ka[use], kb[use]
        s6 = sigma6[ka, kb] / r2[use] ** 3
        lj += float((4 * epsilon[ka, kb] * s6 * (s6 - 1) - offset[ka, kb]).sum())
        if f.pme:
            distance = np.sqrt(r2)
            screened = _look_up(np, table, alpha * distance)
            coulomb += float((q[a] * q[b] * screened / distance).sum())
    if not f.pme:
        return lj, 0.0
    if len(r):
        coulomb -= float((q[i] * q[j] * _each(np, math.erf, alpha * r) / r).sum())
    coulomb -= alpha / math.sqrt(math.pi) * float((q * q).sum())
    coulomb += _reciprocal(np, x, q, side, alpha)
    return lj, COULOMB * coulomb


def _per_atom(np: Any, setup: Setup, value: Callable[[Site], float]) -> Any:
    """Return one number for every atom of the box, in order."""
    return np.concatenate(
        [np.tile([value(s) for s in kind.sites], n) for kind, n in setup.contents]
    )


def _each(np: Any, function: Callable[[float], float], values: Any) -> Any:
    return np.fromiter(map(function, values.tolist()), float, len(values))


def _bonded_pairs(np: Any, setup: Setup, x: Any, side: Any) -> list[tuple[Any, Any, Any]]:
    """List pairs up to two bonds apart, and pairs three bonds apart, with their distance."""
    found: list[list[Any]] = [[], []]
    first = 0
    for kind, n in setup.contents:
        size = len(kind.sites)
        starts = first + size * np.arange(n)[:, None, None]
        rows: list[list[tuple[int, int]]] = [[], []]
        for pair, bonds in kind.separations().items():
            rows[bonds == 3].append(pair)
        for part, items in zip(found, rows, strict=True):
            part.append((starts + np.array(items, dtype=int).reshape(-1, 2)).reshape(-1, 2))
        first += n * size
    result = []
    for part in found:
        i, j = np.concatenate(part).T
        gap = x[i] - x[j]
        gap -= side * np.rint(gap / side)
        result.append((i, j, np.sqrt((gap * gap).sum(1))))
    return result


_POINTS = 1000  # of the table for each unit of its argument


def _erfc_table(np: Any) -> Any:
    """Return cubic polynomials that meet erfc and its slope. Their error is below 1e-13."""
    at = np.arange(int((_WIDTH + 0.1) * _POINTS) + 2) / _POINTS
    value = _each(np, math.erfc, at)
    slope = -2 / math.sqrt(math.pi) * np.exp(-at * at) / _POINTS
    rise = value[1:] - value[:-1]
    a, b = slope[:-1], slope[1:]
    return np.stack([value[:-1], a, 3 * rise - 2 * a - b, a + b - 2 * rise])


def _look_up(np: Any, table: Any, values: Any) -> Any:
    values = values * _POINTS
    row = values.astype(int)
    u = values - row
    c0, c1, c2, c3 = (part[row] for part in table)
    return c0 + u * (c1 + u * (c2 + u * c3))


def _reciprocal(np: Any, x: Any, q: Any, side: Any, alpha: float) -> float:
    """Sum the smooth part over wave vectors.

    Changing the sign of one component swaps nothing but signs in the products of cosines
    and sines. The eight products for positive components therefore hold all eight vectors.
    """
    longest = 2 * alpha * _WIDTH
    unit = 2 * math.pi / side
    counts = np.floor(longest / unit).astype(int) + 1
    k2: Any = sum(
        (unit[a] * np.arange(c)).reshape([-1 if b == a else 1 for b in range(3)]) ** 2
        for a, c in enumerate(counts)
    )
    sums = np.zeros((8, *counts))
    for begin in range(0, len(x), 4096):
        part = x[begin : begin + 4096]
        waves = []
        for a, c in enumerate(counts):
            angle = unit[a] * np.outer(np.arange(c), part[:, a])
            waves.append((np.cos(angle), np.sin(angle)))
        for nx in range(counts[0]):
            # Vectors beyond the longest one are left out.
            ny = int((k2[nx, :, 0] <= longest**2).sum())
            nz = int((k2[nx, 0] <= longest**2).sum())
            for product in range(8):
                a, b, c = product >> 2, product >> 1 & 1, product & 1
                if c == 0:
                    front = waves[1][b][:ny] * (q[begin : begin + 4096] * waves[0][a][nx])
                sums[product, nx, :ny, :nz] += front @ waves[2][c][:nz].T
    use = (k2 > 0) & (k2 <= longest**2)
    weight = np.zeros_like(k2)
    weight[use] = np.exp(-k2[use] / (4 * alpha**2)) / k2[use]
    for a in range(3):
        # A component of zero has no partner of the other sign.
        weight *= np.where(np.arange(counts[a]) > 0, 2, 1).reshape(
            [-1 if b == a else 1 for b in range(3)]
        )
    total = float((weight * (sums**2).sum(0)).sum())
    return 2 * math.pi / float(side.prod()) * total
