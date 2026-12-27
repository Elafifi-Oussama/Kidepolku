"""The independent energy: exact values, earlier numbers and boxes of a real size."""

import math
from dataclasses import replace
from itertools import product
from typing import Any

import pytest

from kidepolku import Study, _reference
from kidepolku._reference import MAX_ATOMS, energies, tail
from kidepolku._setup import COULOMB, Interactions, Setup, Site, Species, Stage

np = pytest.importorskip("numpy")
HEAD = "study: simulation\nensemble: NVE\ntemperature: 300 K\ntime: 0.02 ps\nminimize: 0\n"
IONS = """\
molecule na: 5
  atoms: element charge[e] sigma[nm] epsilon[kJ/mol]
    Na 1 0.24 0.37
molecule cl: 5
  atoms: element charge[e] sigma[nm] epsilon[kJ/mol]
    Cl -1 0.44 0.15
"""


def box_of(
    contents: list[tuple[Species, int]],
    box: tuple[float, float, float],
    x: Any,
    **words: Any,
) -> Setup:
    rule: dict[str, Any] = dict(
        cutoff=0.9, shift=False, tail=False, pme=True, accuracy=1e-4,
        mixing="Lorentz-Berthelot", lj14=0.5, q14=0.75,
    )  # fmt: skip
    stage = Stage("a", "NVE", 1, 300.0, None, None, None, 0.1, 2.0)
    return Setup(
        tuple(contents), box, x, None, Interactions(**(rule | words)), 0, (stage,), 0.001,
        1, 1, 1, 1,
    )  # fmt: skip


def pair_of_chains() -> Species:
    """Return two charged chains of five atoms without a bond between them."""
    sites: list[Site] = []
    shape: list[tuple[float, float, float]] = []
    bonds: list[tuple[int, int, float, float | None]] = []
    for chain, shift in (("A", 0.0), ("B", 0.45)):
        first = len(sites)
        for i, charge in enumerate((0.4, -0.3, 0.2, -0.6, 0.8 if chain == "A" else -0.2)):
            sites.append(
                Site(
                    f"C{i}",
                    "C",
                    12.0,
                    charge,
                    0.3 + 0.02 * i,
                    0.2 + 0.1 * i,
                    f"{chain}:1:LIG",
                )
            )
            shape.append((0.12 * i, 0.09 * (i % 2), shift))
            if i:
                bonds.append((first + i - 1, first + i, 0.15, 1000.0))
    return Species("p", tuple(sites), tuple(shape), tuple(bonds), assembly=True)


@pytest.mark.parametrize("shift", [False, True])
def test_two_chains_with_charge_against_a_plain_double_loop(shift: bool) -> None:
    kind = pair_of_chains()
    ion = Species("cl", (Site("Cl", "Cl", 35.45, -1.0, 0.44, 0.15),), ((0.0, 0.0, 0.0),))
    box = np.array((2.0, 2.1, 2.3))
    draw = np.random.default_rng(4)
    shape = np.array(kind.shape)
    # The second copy is cut by the edge of the box, as it is in engine files.
    x = np.concatenate([shape + 0.4, shape + 1.5, draw.uniform(0, 1, (1, 3)) * 0.2 + 1.2])
    x = np.concatenate([x[:10], x[10:20] % box, x[20:]])
    setup = box_of([(kind, 2), (ion, 1)], tuple(box), x, shift=shift)
    f = setup.interactions
    sites = setup.sites
    bonds = {
        (f0 + i, f0 + j): d for f0 in (0, 10) for (i, j), d in kind.separations().items()
    }
    lj = bare = 0.0

    def well(r: float, sigma: float, epsilon: float) -> float:
        return 4 * epsilon * ((sigma / r) ** 12 - (sigma / r) ** 6)

    images = np.array(list(product((-1, 0, 1), repeat=3))) * box
    for i in range(len(x)):
        for j in range(i + 1, len(x)):
            r = float(np.sqrt(((x[i] - x[j] + images) ** 2).sum(1)).min())
            sigma, epsilon = f.pair(sites[i], sites[j])
            apart = bonds.get((i, j), 9)
            if apart == 3:
                lj += 0.5 * well(r, sigma, epsilon)
                bare += (0.75 - 1) * sites[i].charge * sites[j].charge / r
            elif apart < 3:
                bare -= sites[i].charge * sites[j].charge / r
            elif r < f.cutoff:
                lj += well(r, sigma, epsilon)
                lj -= well(f.cutoff, sigma, epsilon) if shift else 0
    found = energies(setup)
    assert found["lennard-jones"] == pytest.approx(lj, rel=1e-12)
    # Without bonds every pair and image counts. The difference is a sum over bonded pairs.
    free = Species("p", kind.sites, kind.shape, assembly=True)
    whole = energies(replace(setup, contents=((free, 2), (ion, 1))))["coulomb"]
    assert found["coulomb"] - whole == pytest.approx(COULOMB * bare, abs=1e-6)


def test_energy_does_not_depend_on_the_split(monkeypatch: pytest.MonkeyPatch) -> None:
    text = HEAD + "box: 2.6 3.1 4.4 nm\n" + IONS + "molecule w: 900\n  model: TIP3P\n"
    setup = Study.parse(text).setup()
    found = energies(setup)
    # The version that summed every pair of the box in 0.5.0.dev2 gave these numbers.
    assert found["lennard-jones"] == pytest.approx(-1049.57003318, rel=1e-6)
    assert found["coulomb"] == pytest.approx(-1683.710342, rel=1e-6)
    monkeypatch.setattr(_reference, "_WIDTH", 5.4)
    assert energies(setup)["coulomb"] == pytest.approx(found["coulomb"], abs=1e-4)


def test_rock_salt_of_a_real_size() -> None:
    """The old sum over all pairs refused more than 20 000 atoms."""
    edge, step = 28, 0.282
    grid = np.array(list(product(range(edge), repeat=3)))
    odd = grid.sum(1) % 2 == 1
    x = np.concatenate([grid[~odd], grid[odd]]) * step + 0.01
    ions = [
        Species(s, (Site(s, s, 30.0, q, 0.1, 0.0),), ((0.0, 0.0, 0.0),))
        for s, q in (("Na", 1.0), ("Cl", -1.0))
    ]
    half = edge**3 // 2
    setup = box_of([(ions[0], half), (ions[1], half)], (edge * step,) * 3, x)
    assert 20_000 < setup.atoms < MAX_ATOMS and MAX_ATOMS >= 60_000
    per_pair = energies(setup)["coulomb"] / half
    assert per_pair * step / -COULOMB == pytest.approx(1.7475645946, abs=2e-8)


def test_limits_are_named() -> None:
    ar = Species("ar", (Site("Ar", "Ar", 39.95, 0.0, 0.34, 1.0),), ((0.0, 0.0, 0.0),))
    x = np.zeros((2, 3))
    x[1] = 0.4
    small = box_of([(ar, 2)], (1.7, 3.0, 3.0), x, pme=False)
    with pytest.raises(ValueError, match="half of the shortest side"):
        energies(small)
    fine = box_of([(ar, 2)], (1.9, 3.0, 3.0), x, pme=False, tail=True)
    r = 0.4 * math.sqrt(3)
    pair = 4 * ((0.34 / r) ** 12 - (0.34 / r) ** 6)
    assert energies(fine)["lennard-jones"] == pytest.approx(pair + tail(fine), rel=1e-12)
    with pytest.raises(ValueError, match="limited to"):
        energies(box_of([(ar, MAX_ATOMS + 1)], (9, 9, 9), np.zeros((MAX_ATOMS + 1, 3))))
