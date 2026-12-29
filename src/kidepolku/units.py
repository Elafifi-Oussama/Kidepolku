"""Small scalar quantity algebra with explicit dimensions and decimal unit scales."""

from __future__ import annotations

import math
from dataclasses import dataclass
from fractions import Fraction
from functools import total_ordering
from typing import overload


class UnitError(ValueError):
    """Raised when a calculation combines incompatible physical dimensions."""


def _number(value: float) -> float:
    if (
        isinstance(value, bool)
        or not isinstance(value, (int, float))
        or not math.isfinite(value)
    ):
        raise ValueError(f"Expected a finite scalar, got {value!r}. Check the input data.")
    return float(value)


@dataclass(frozen=True, slots=True)
class Unit:
    """A label, exponents of m, kg, s, K, mol and e, and a power-of-ten scale."""

    symbol: str
    dimensions: tuple[int, ...]
    exponent: int = 0

    def __post_init__(self) -> None:
        if len(self.dimensions) != 6 or not all(
            type(d) is int for d in (*self.dimensions, self.exponent)
        ):
            raise ValueError(
                "Provide six integer dimensions and an integer scale exponent."
            )
        if not self.symbol or any(c.isspace() for c in self.symbol):
            raise ValueError("Use a nonempty unit symbol without whitespace.")

    def __repr__(self) -> str:
        return self.symbol

    def _group(self) -> str:
        return f"({self})" if any(c in self.symbol for c in "*/^") else self.symbol

    @overload
    def __mul__(self, other: Unit) -> Unit: ...
    @overload
    def __mul__(self, other: float | Quantity) -> Quantity: ...

    def __mul__(self, other: float | Unit | Quantity) -> Unit | Quantity:
        if isinstance(other, Unit):
            if self == one:
                return other
            if other == one:
                return self
            if self == other:
                return self**2
            dims = tuple(
                a + b for a, b in zip(self.dimensions, other.dimensions, strict=True)
            )
            return Unit(
                f"{self._group()}*{other._group()}", dims, self.exponent + other.exponent
            )
        if isinstance(other, Quantity):
            return other * self
        return Quantity(other, self)

    def __rmul__(self, value: float) -> Quantity:
        return Quantity(value, self)

    def __truediv__(self, other: Unit) -> Unit:
        if self == other:
            return one
        if other == one:
            return self
        dims = tuple(a - b for a, b in zip(self.dimensions, other.dimensions, strict=True))
        return Unit(f"{self}/{other._group()}", dims, self.exponent - other.exponent)

    def __rtruediv__(self, value: float) -> Quantity:
        return Quantity(value, one / self)

    def __pow__(self, power: int) -> Unit:
        if type(power) is not int:
            raise UnitError(f"Use an integer power for {self} to keep whole dimensions.")
        if power == 0:
            return one
        if power == 1 or self == one:
            return self
        return Unit(
            f"{self._group()}^{power}",
            tuple(d * power for d in self.dimensions),
            self.exponent * power,
        )


@total_ordering
@dataclass(frozen=True, slots=True, eq=False)
class Quantity:
    """A finite scalar in a display unit. Try (1 * ps).to(fs)."""

    value: float
    unit: Unit

    def __post_init__(self) -> None:
        object.__setattr__(self, "value", _number(self.value))
        if not isinstance(self.unit, Unit):
            raise UnitError("Attach a physical unit to the number, for example 3 * nm.")

    def __repr__(self) -> str:
        return f"{self.value:.12g}" + ("" if self.unit == one else f" {self.unit}")

    def to(self, unit: Unit) -> Quantity:
        """Convert to a compatible unit, retaining the physical dimensions."""
        if not isinstance(unit, Unit):
            raise UnitError(f"Pass a unit to .to(), for example .to({self.unit}).")
        if self.unit.dimensions != unit.dimensions:
            raise UnitError(
                f"Incompatible units {self.unit} and {unit}. Check which physical "
                f"quantity you intended and use matching dimensions before converting to {unit}."
            )
        shift = self.unit.exponent - unit.exponent
        if not shift:
            return Quantity(self.value, unit)
        # Scale the decimal spelling exactly before rounding back to a float.
        value = float(Fraction(str(self.value)) * Fraction(10) ** shift)
        if value == 0 and self.value != 0:
            raise ArithmeticError(
                f"Conversion from {self.unit} to {unit} underflowed. Use a closer unit."
            )
        return Quantity(value, unit)

    def _matching(self, other: Quantity) -> float:
        if not isinstance(other, Quantity):
            raise UnitError(
                f"A bare number has no unit. Supply a quantity compatible with {self.unit}."
            )
        return other.to(self.unit).value

    def __add__(self, other: Quantity) -> Quantity:
        return Quantity(self.value + self._matching(other), self.unit)

    def __sub__(self, other: Quantity) -> Quantity:
        return Quantity(self.value - self._matching(other), self.unit)

    def __neg__(self) -> Quantity:
        return Quantity(-self.value, self.unit)

    def __abs__(self) -> Quantity:
        return Quantity(abs(self.value), self.unit)

    def __mul__(self, other: float | Unit | Quantity) -> Quantity:
        if isinstance(other, Quantity):
            return Quantity(self.value * other.value, self.unit * other.unit)
        if isinstance(other, Unit):
            return Quantity(self.value, self.unit * other)
        return Quantity(self.value * _number(other), self.unit)

    def __rmul__(self, value: float) -> Quantity:
        return self * value

    def __truediv__(self, other: float | Unit | Quantity) -> Quantity:
        if isinstance(other, Quantity):
            if self.unit.dimensions == other.unit.dimensions:
                return Quantity(self.value / self._matching(other), one)
            return Quantity(self.value / other.value, self.unit / other.unit)
        if isinstance(other, Unit):
            return Quantity(self.value, self.unit / other)
        return Quantity(self.value / _number(other), self.unit)

    def __rtruediv__(self, value: float) -> Quantity:
        return Quantity(_number(value) / self.value, one / self.unit)

    def __pow__(self, power: int) -> Quantity:
        unit = self.unit**power
        return Quantity(self.value**power, unit)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Quantity):
            return NotImplemented
        return self.value == self._matching(other)

    def __lt__(self, other: Quantity) -> bool:
        return self.value < self._matching(other)


one = Unit("1", (0, 0, 0, 0, 0, 0))
rad = Unit("rad", one.dimensions)
m = Unit("m", (1, 0, 0, 0, 0, 0))
nm = Unit("nm", m.dimensions, -9)
angstrom = Unit("angstrom", m.dimensions, -10)
kg = Unit("kg", (0, 1, 0, 0, 0, 0))
g = Unit("g", kg.dimensions, -3)
s = Unit("s", (0, 0, 1, 0, 0, 0))
fs = Unit("fs", s.dimensions, -15)
ps = Unit("ps", s.dimensions, -12)
K = Unit("K", (0, 0, 0, 1, 0, 0))
mol = Unit("mol", (0, 0, 0, 0, 1, 0))
e = Unit("e", (0, 0, 0, 0, 0, 1))
Pa = Unit("Pa", (-1, 1, -2, 0, 0, 0))
MPa = Unit("MPa", Pa.dimensions, 6)
bar = Unit("bar", Pa.dimensions, 5)
J = Unit("J", (2, 1, -2, 0, 0, 0))
kJ = Unit("kJ", J.dimensions, 3)

mol_per_liter = Unit("mol/L", (mol / m**3).dimensions, 3)
g_per_cm3 = Unit("g/cm^3", (g / m**3).dimensions, 3)
g_per_mol = g / mol
km_per_mol = Unit("km/mol", (m / mol).dimensions, 3)
m2_per_s = Unit("m^2/s", (m**2 / s).dimensions)
inverse_cm = Unit("cm^-1", (-1, 0, 0, 0, 0, 0), 2)
kJ_per_mol = kJ / mol
KJ_PER_KCAL = 4.184  # Thermochemical calorie, exactly 4.184 J.
