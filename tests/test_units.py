import operator
from collections.abc import Callable

import pytest

from kidepolku.units import (
    J,
    K,
    Pa,
    Quantity,
    UnitError,
    angstrom,
    bar,
    e,
    fs,
    g,
    kg,
    kJ,
    m,
    mol,
    nm,
    one,
    ps,
    s,
)


def test_decimal_conversions() -> None:
    assert 3 * nm == 30 * angstrom == 3e-9 * m
    assert (1 * ps).to(fs).value == 1000
    assert 1 * ps == 1e-12 * s
    assert 1 * bar == 100_000 * Pa
    assert 1 * kJ / mol == 1000 * (J / mol)
    assert 1 * kg / mol == 1000 * g / mol
    assert repr(1.0 * (kJ / mol)) == "1 kJ/mol"
    assert repr(0.25 * e) == "0.25 e"


def test_arithmetic() -> None:
    assert 1 * nm + 2 * angstrom == 1.2 * nm
    assert 2 * ps - 1 * ps == 1000 * fs
    assert 0 * K < 3 * K <= 3 * K
    assert 2 * bar > 1 * Pa and 20 * angstrom >= 2 * nm
    assert abs(-(3 * e)) == 3 * e
    assert nm * 2 == (2 * nm / 2) * 2
    assert 1 * nm / (5 * angstrom) == 2 * one
    assert (2 * nm) ** 3 == 8000 * angstrom**3
    assert (3 * nm) ** 0 == 1 * one
    assert (2 * nm) ** -1 == 1 / (2 * nm)
    assert 1 / nm == 1e9 / m
    assert (Pa * (2 * m**3)).to(J) == 2 * J
    assert (kg * m**2 / s**2) * 2 == 2 * J
    assert (2 * nm) * (3 * nm) == 6 * nm**2
    with pytest.raises(ZeroDivisionError):
        _ = 1 * e / 0


@pytest.mark.parametrize(
    "op",
    [
        operator.add,
        operator.sub,
        operator.lt,
        operator.le,
        operator.eq,
        operator.ne,
        operator.gt,
        operator.ge,
    ],
)
def test_incompatible(op: Callable[[Quantity, Quantity], object]) -> None:
    with pytest.raises(UnitError, match="fs and nm.*Check"):
        op(3 * nm, 2 * fs)


def test_molar_is_distinct() -> None:
    with pytest.raises(UnitError, match="kJ/mol and J"):
        (1 * kJ / mol).to(J)


@pytest.mark.parametrize("value", [float("inf"), float("nan"), True])
def test_invalid_scalars(value: float) -> None:
    with pytest.raises(ValueError, match="finite"):
        _ = value * K
