"""An independent energy of the starting structure, used to verify every translation.

It shares no code with an engine or a translator. Lennard-Jones pairs are summed directly
in double precision and charges with a converged Ewald sum.
"""

from __future__ import annotations

import math
from importlib import import_module
from math import erf
from typing import Any

from ._setup import COULOMB, Setup, type_key

TERMS = ("bonds", "angles", "torsions", "lennard-jones", "coulomb")
MAX_ATOMS = 20_000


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
    f, sites = setup.interactions, setup.sites
    n = len(sites)
    if n > MAX_ATOMS:
        raise ValueError(f"The reference energy is limited to {MAX_ATOMS} atoms.")
    x, side = setup.positions, np.array(setup.box)
    q = np.array([s.charge for s in sites])
    order = {type_key(s): i for i, s in enumerate(setup.types())}
    kind = np.array([order[type_key(s)] for s in sites])
    mixed = [[f.pair(a, b) for b in setup.types()] for a in setup.types()]
    sigma6 = np.array([[m[0] ** 6 for m in row] for row in mixed])
    epsilon = np.array([[m[1] for m in row] for row in mixed])
    edge = sigma6 / f.cutoff**6
    offset = 4 * epsilon * edge * (edge - 1) if f.shift else np.zeros_like(epsilon)
    # The splitting parameter makes both Ewald sums converge to about 1e-9.
    reach = float(side.min()) / 2
    alpha = 4.6 / reach
    excluded: list[tuple[int, int]] = []
    close: list[tuple[int, int]] = []
    for species, start in setup.molecules:
        for (i, j), distance in species.separations().items():
            (close if distance == 3 else excluded).append((start + i, start + j))
    hidden: dict[int, list[int]] = {}
    for i, j in excluded + close:
        hidden.setdefault(i, []).append(j)
        hidden.setdefault(j, []).append(i)
    lj = coulomb = 0.0
    erfc = np.vectorize(math.erfc, otypes=[float])
    grid = np.linspace(0, 5.2, 200_001)
    values = erfc(grid)
    step = max(1, 4_000_000 // n)
    for begin in range(0, n, step):
        end = min(n, begin + step)
        d = x[begin:end, None] - x[None]
        d -= side * np.rint(d / side)
        r2 = (d * d).sum(-1)
        for i in range(begin, end):
            r2[i - begin, i] = np.inf
            r2[i - begin, hidden.get(i, [])] = np.inf
        near = r2 < f.cutoff**2
        a, b = np.nonzero(near)
        s6 = sigma6[kind[a + begin], kind[b]] / r2[near] ** 3
        pair = 4 * epsilon[kind[a + begin], kind[b]] * s6 * (s6 - 1)
        lj += 0.5 * float((pair - offset[kind[a + begin], kind[b]]).sum())
        if f.pme:
            near = r2 < reach**2
            a, b = np.nonzero(near)
            r = np.sqrt(r2[near])
            # Linear interpolation on a fine grid is accurate to 1e-10 here.
            screened = np.interp(alpha * r, grid, values)
            coulomb += 0.5 * float((q[a + begin] * q[b] * screened / r).sum())
    for i, j in close:
        d = x[i] - x[j]
        r = float(np.sqrt(((d - side * np.rint(d / side)) ** 2).sum()))
        sigma, eps = mixed[kind[i]][kind[j]]
        s6 = (sigma / r) ** 6
        lj += f.lj14 * 4 * eps * s6 * (s6 - 1)
        coulomb += float(q[i] * q[j]) * (f.q14 - erf(alpha * r)) / r
    if not f.pme:
        return lj, 0.0
    for i, j in excluded:
        d = x[i] - x[j]
        r = float(np.sqrt(((d - side * np.rint(d / side)) ** 2).sum()))
        coulomb -= float(q[i] * q[j]) * erf(alpha * r) / r
    coulomb -= alpha / math.sqrt(math.pi) * float((q * q).sum())
    coulomb += _reciprocal(np, x, q, side, alpha)
    return lj, COULOMB * coulomb


def _reciprocal(np: Any, x: Any, q: Any, side: Any, alpha: float) -> float:
    """Sum the smooth part over wave vectors, using that k and -k are equal."""
    longest = 2 * alpha * 4.6
    counts = np.ceil(longest * side / (2 * math.pi)).astype(int)
    total = 0.0
    phases = [
        np.exp(1j * 2 * math.pi / side[a] * np.outer(np.arange(-c, c + 1), x[:, a]))
        for a, c in enumerate(counts)
    ]
    kz = 2 * math.pi / side[2] * np.arange(-counts[2], counts[2] + 1)
    for nx in range(counts[0] + 1):
        kx = 2 * math.pi / side[0] * nx
        for ny in range(-counts[1], counts[1] + 1):
            ky = 2 * math.pi / side[1] * ny
            k2 = kx * kx + ky * ky + kz * kz
            use = (k2 > 0) & (k2 <= longest**2)
            if not use.any():
                continue
            front = q * phases[0][nx + counts[0]] * phases[1][ny + counts[1]]
            density = phases[2][use] @ front
            weight = np.exp(-k2[use] / (4 * alpha**2)) / k2[use]
            total += (1 if nx == 0 else 2) * float((weight * abs(density) ** 2).sum())
    return 2 * math.pi / float(side.prod()) * total
