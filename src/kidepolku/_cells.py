"""Find close pairs of atoms in a rectangular periodic box in a time that grows with the atoms."""

from __future__ import annotations

import itertools
from collections.abc import Iterator
from typing import Any

# Candidates that are looked at together. Each one needs about 60 bytes.
_PART = 2_000_000


def pairs(
    np: Any, x: Any, side: Any, reach: float, split: int = 1
) -> Iterator[tuple[Any, Any, Any]]:
    """Yield every pair closer than reach once, as two atom lists and squared distances.

    The box is cut into cells of about reach / split. Only neighbouring cells are compared.
    reach must not exceed half of the shortest side, because the nearest image is used.
    """
    cells = np.maximum(1, np.floor(side * split / reach)).astype(int)
    place = np.floor(x / side % 1.0 * cells).astype(int) % cells
    flat = np.ravel_multi_index(place.T, tuple(cells))
    order = np.argsort(flat, kind="stable")
    # Atoms of one cell lie beside each other from here on.
    home, near = flat[order], x[order].T.copy()
    count = np.bincount(flat, minlength=int(cells.prod()))
    first = np.cumsum(count) - count
    spot = place[order]
    steps = [range(-split, split + 1) if c > 2 * split else range(int(c)) for c in cells]
    width = side / cells
    index = np.arange(len(x))
    for step in itertools.product(*steps):
        # The shortest distance between two such cells. A step may also go the other way.
        apart = np.minimum(np.abs(step), cells - np.abs(step))
        if ((np.maximum(0, apart - 1) * width) ** 2).sum() >= reach**2:
            continue
        if any(step):
            other = np.ravel_multi_index(((spot + step) % cells).T, tuple(cells))
            begin, number = first[other], np.where(other > home, count[other], 0)
        else:
            begin = index + 1
            number = first[home] + count[home] - begin
        ends = np.cumsum(number)
        edges = np.searchsorted(ends, np.arange(_PART, ends[-1] + _PART, _PART)) + 1
        low = 0
        for high in np.minimum(edges, len(x)):
            many = number[low:high]
            total = int(many.sum())
            if total:
                i = np.repeat(index[low:high], many)
                jump = begin[low:high] - (np.cumsum(many) - many)
                j = np.repeat(jump, many) + np.arange(total)
                r2 = np.zeros(total)
                for axis in range(3):
                    gap = near[axis][i] - near[axis][j]
                    gap -= side[axis] * np.rint(gap / side[axis])
                    r2 += gap * gap
                keep = np.flatnonzero(r2 < reach**2)
                yield order[i[keep]], order[j[keep]], r2[keep]
            low = high
