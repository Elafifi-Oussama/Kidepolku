from dataclasses import replace

import pytest

from kidepolku import (
    Atom,
    Box,
    J,
    K,
    LennardJones,
    Pa,
    System,
    UnitError,
    angstrom,
    fs,
    g_per_mol,
    kg,
    kJ_per_mol,
    m,
    mol,
    nm,
    ps,
)
from kidepolku.lammps import real

LJ = LennardJones(0.996 * kJ_per_mol, 0.3405 * nm, 0.85125 * nm)


@pytest.mark.parametrize(
    "x,u,f",
    [
        (1.0, 0.0, 24.0),
        (2 ** (1 / 6), -1.0, 0.0),
        (2.0, -63 / 1024, -93 / 512),
        (2.5, 0.0, 0.0),
        (3.0, 0.0, 0.0),
    ],
)
def test_analytic_pair(x: float, u: float, f: float) -> None:
    r = (x * LJ.sigma).to(angstrom)
    assert LJ.pair_energy(r).to(kJ_per_mol).value == pytest.approx(u * 0.996)
    assert LJ.pair_force(r).to(kJ_per_mol / nm).value == pytest.approx(
        f * 0.996 / 0.3405, abs=1e-12
    )
    shifted = replace(LJ, shift=True)
    offset = 0.016316891136 if x < 2.5 else 0
    assert shifted.pair_energy(r).value == pytest.approx((u + offset) * 0.996)
    assert shifted.pair_force(r) == LJ.pair_force(r)


def test_pair_gradient() -> None:
    r = 0.42 * nm
    h = 1e-6 * nm
    gradient = (LJ.pair_energy(r + h) - LJ.pair_energy(r - h)) / (2 * h)
    assert LJ.pair_force(r).value == pytest.approx(-gradient.value, rel=1e-8)


def test_model_validation() -> None:
    with pytest.raises(UnitError):
        replace(LJ, epsilon=1 * J)
    with pytest.raises(ValueError, match="sigma"):
        replace(LJ, sigma=0 * nm)
    with pytest.raises(UnitError):
        LJ.pair_force(1 * K)
    with pytest.raises(ValueError, match="distance"):
        LJ.pair_energy(0 * nm)
    with pytest.raises(UnitError):
        Atom("Ar", mass=1 * kg)
    with pytest.raises(ValueError, match="mass"):
        Atom("Ar", mass=0 * g_per_mol)
    ar = Atom("Ar", mass=39.948 * g_per_mol)
    sys = System.from_atoms([ar] * 8, Box.cubic(2 * nm)).on_grid((2, 2, 2))
    assert sys.inspect().atoms == 8
    assert all(a.mass == ar.mass for a in sys.atoms())


def test_real_conversions() -> None:
    assert (0.039948 * kg / mol).to(g_per_mol).value == 39.948
    assert (0.002 * ps).to(fs).value == 2
    assert (0.3405 * nm).to(angstrom).value == 3.405
    assert real.to_kcal_per_mol(4184 * J / mol) == 1.0
    assert real.energy(-2) == -8.368 * kJ_per_mol
    assert real.pressure(2) == 202650 * Pa
    assert real.position(-4) == -0.4 * nm
    assert real.velocity(2) == 200 * nm / ps
    assert real.force(-1) == -41.84 * kJ_per_mol / nm
    assert real.per_cell(1 * kJ_per_mol).to(J).value == pytest.approx(
        1.660539067e-21, abs=1e-30
    )
    assert real.per_cell(1 * kJ_per_mol / nm).to(J / m).value == pytest.approx(
        1.660539067e-12, abs=1e-21
    )
