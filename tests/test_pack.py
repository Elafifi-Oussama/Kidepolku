"""Starting positions: small mixtures stay as they were, a large molecule gets its water."""

import hashlib
import math
from typing import Any

import pytest

from kidepolku import StudyError
from kidepolku._build import _water
from kidepolku._cells import pairs
from kidepolku._pack import place, taken_volume
from kidepolku._setup import Site, Species

np = pytest.importorskip("numpy")
WATER = _water("w", "SPC/E")
Contents = list[tuple[Species, int]]


def atom(symbol: str, charge: float, sigma: float, epsilon: float) -> Species:
    site = Site(symbol, symbol, 30.0, charge, sigma, epsilon)
    return Species(symbol.lower(), (site,), ((0.0, 0.0, 0.0),))


def chain(n: int) -> Species:
    """Return a flat zigzag of n beads that are 0.154 nm apart."""
    return Species(
        "chain",
        tuple(Site(f"C{i}", "C", 14.0, 0.0, 0.39, 0.4) for i in range(n)),
        tuple((0.125 * i, 0.09 * (i % 2), 0.0) for i in range(n)),
        tuple((i, i + 1, math.hypot(0.125, 0.09), 1e5) for i in range(n - 1)),
    )


def shell(radius: float, name: str = "shell") -> Species:
    """Return a closed ball of carbon atoms that is hollow inside."""
    n = round(4 * math.pi * radius**2 / 0.14**2)
    rows = []
    for i in range(n):
        z = 1 - (2 * i + 1) / n
        turn, flat = math.pi * (1 + math.sqrt(5)) * i, math.sqrt(1 - z * z)
        rows.append((flat * math.cos(turn), flat * math.sin(turn), z))
    return Species(
        name,
        tuple(Site(f"C{i}", "C", 12.0, 0.0, 0.34, 0.36, f"A:{i}:LIG") for i in range(n)),
        tuple((radius * x, radius * y, radius * z) for x, y, z in rows),
        assembly=True,
    )


ARGON, KRYPTON = atom("Ar", 0, 0.3405, 0.996), atom("Kr", 0, 0.36, 1.42)
SODIUM, CHLORIDE = atom("Na", 1, 0.24, 0.37), atom("Cl", -1, 0.44, 0.15)


def contacts(contents: Contents, x: Any, side: Any) -> tuple[float, float]:
    """Return the shortest distance between molecules, for heavy atoms and for any."""
    sizes = [len(kind.sites) for kind, n in contents for _ in range(n)]
    owner = np.repeat(np.arange(len(sizes)), sizes)
    heavy = np.array(
        [s.element != "H" for k, n in contents for _ in range(n) for s in k.sites]
    )
    found = [9.0, 9.0]
    for i, j, r2 in pairs(np, x, np.array(side), 0.4):
        other = owner[i] != owner[j]
        both = other & heavy[i] & heavy[j]
        found = [
            min(found[0], float(np.sqrt(r2[both]).min(initial=9))),
            min(found[1], float(np.sqrt(r2[other]).min(initial=9))),
        ]
    return found[0], found[1]


@pytest.mark.parametrize("split", [1, 2, 3])
@pytest.mark.parametrize(
    "side, reach", [((3, 3, 3), 0.9), ((2, 2, 9), 0.99), ((2, 2.6, 3.1), 1.0)]
)
def test_cells_find_the_same_pairs_as_a_full_search(
    side: tuple[float, ...], reach: float, split: int
) -> None:
    box = np.array(side, dtype=float)
    x = np.random.default_rng(3).uniform(-2, 2, (400, 3)) * box
    i, j = np.triu_indices(400, 1)
    gap = x[i] - x[j]
    gap -= box * np.rint(gap / box)
    r2 = (gap**2).sum(1)
    near = r2 < reach**2
    wanted = dict(zip(zip(i[near], j[near], strict=True), r2[near], strict=True))
    parts = list(pairs(np, x, box, reach, split))
    found = [
        ((min(a, b), max(a, b)), r) for part in parts for a, b, r in zip(*part, strict=True)
    ]
    assert len(found) == len(wanted)
    assert dict(found) == pytest.approx(wanted)


@pytest.mark.parametrize(
    "contents, box, seed, digest",
    [
        ([(WATER, 220)], (1.9, 1.9, 1.9), 1, "48b2171da52a3683"),
        ([(WATER, 700)], (2.2, 2.6, 3.7), 42, "1a69ab26784342e7"),
        ([(ARGON, 100), (KRYPTON, 80)], (2.3, 2.3, 2.3), 1, "8b519a70c3bdc157"),
        (
            [(SODIUM, 6), (WATER, 500), (CHLORIDE, 6)],
            (2.5, 2.5, 2.5),
            42,
            "87f3e8d80a0abe38",
        ),
        ([(chain(4), 60)], (2.4, 2.6, 3.4), 1, "308851453aba5d39"),
        ([(chain(8), 4), (WATER, 600)], (2.8, 2.8, 2.8), 42, "1be2be1f5636e8f6"),
        ([(chain(20), 1), (WATER, 900)], (3.1, 3.1, 3.1), 1, "342e54770142ce5e"),
        ([(chain(12), 1)], (3.0, 3.0, 3.0), 42, "de13c3b705ceb922"),
    ],
    ids="water flat argon salt butane octane eicosane one".split(),
)
def test_positions_of_earlier_studies_do_not_change(
    contents: Contents, box: tuple[float, ...], seed: int, digest: str
) -> None:
    """The digests were made with version 0.5.0.dev2, before large molecules had a way."""
    x = place(np, contents, box, seed)
    # In steps of 1e-6 nm, because another processor may round the last bit differently.
    text = np.rint(1e6 * x).astype("<i8").tobytes()
    assert hashlib.sha256(text).hexdigest()[:16] == digest


def test_large_molecule_keeps_its_place_and_its_core_stays_dry() -> None:
    ball = shell(0.8)
    contents = [(SODIUM, 5), (ball, 1), (WATER, 1900), (CHLORIDE, 5)]
    side = 4.0
    x = place(np, contents, (side,) * 3, 7)
    size = len(ball.sites)
    centre = np.full(3, side / 2)
    assert x[5 : 5 + size] - centre == pytest.approx(np.array(ball.shape), abs=1e-3)
    others = np.concatenate([x[:5], x[5 + size : -5 : 3], x[-5:]])
    gap = others - centre
    gap -= side * np.rint(gap / side)
    # The hollow core has room for about 20 water molecules, but no way in.
    assert np.linalg.norm(gap, axis=1).min() > 0.8 + 0.2
    heavy, nearest = contacts(contents, x, (side,) * 3)
    assert heavy > 0.22 and nearest > 0.155
    oxygen, hydrogen = x[5 + size : -5 : 3], x[6 + size : -5 : 3]
    assert np.linalg.norm(hydrogen - oxygen, axis=1) == pytest.approx(0.1)
    assert np.array_equal(x, place(np, contents, (side,) * 3, 7))
    assert not np.array_equal(x, place(np, contents, (side,) * 3, 8))


def test_several_large_molecules_are_spread_out() -> None:
    ball = shell(0.7)
    contents = [(WATER, 2000), (ball, 2), (chain(5), 20)]
    box = (4.6, 4.6, 4.6)
    x = place(np, contents, box, 3)
    size = len(ball.sites)
    first, second = (x[6000 + m * size : 6000 + (m + 1) * size].mean(0) for m in (0, 1))
    gap = second - first
    gap -= 4.6 * np.rint(gap / 4.6)
    assert first == pytest.approx(2.3)
    # The farthest point of a cube from its centre is its corner, 0.87 of the side away.
    assert np.linalg.norm(gap) > 0.8 * 4.6
    assert contacts(contents, x, box)[0] > 0.22


@pytest.mark.parametrize(
    "contents, side, message",
    [
        ([(shell(1.0), 1)], 2.1, "box: shell is 2 nm wide .* its own images"),
        ([(shell(0.8), 4), (WATER, 5)], 2.4, "does not fit beside the others"),
        ([(shell(0.8), 1), (WATER, 2000)], 3.6, "need about .* nm3, but the box has 46.7"),
    ],
    ids=["images", "others", "water"],
)
def test_full_box_is_refused_with_a_reason(
    contents: Contents, side: float, message: str
) -> None:
    with pytest.raises(StudyError, match=message):
        place(np, contents, (side,) * 3, 1)


def test_volume_that_water_cannot_enter() -> None:
    # A liquid of N water molecules has 33.4 of them in each nm3.
    assert taken_volume([(WATER, 1)]) == pytest.approx(1 / 33.4, rel=0.03)
    ball = Species("b", (Site("X", "Xe", 131.0, 0.0, 0.4, 1.0),), ((0.0, 0.0, 0.0),))
    sphere = 4 / 3 * math.pi * (0.61 * 0.4) ** 3
    assert taken_volume([(ball, 3)]) == pytest.approx(3 * sphere, rel=0.01)
    assert taken_volume([(SODIUM, 2), (CHLORIDE, 2)]) == pytest.approx(0.12)
    assert taken_volume([]) == 0
