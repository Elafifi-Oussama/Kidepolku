"""Analytic pair checks for a single-species 12-6 Lennard-Jones model."""

from dataclasses import dataclass

from .molecule import magnitude
from .units import Quantity, kJ_per_mol, nm


@dataclass(frozen=True)
class LennardJones:
    """Truncate at the cutoff. Optional energy shifting leaves forces unchanged."""

    epsilon: Quantity
    sigma: Quantity
    cutoff: Quantity
    shift: bool = False

    def __post_init__(self) -> None:
        for name, value, unit in (
            ("epsilon", self.epsilon, kJ_per_mol),
            ("sigma", self.sigma, nm),
            ("cutoff", self.cutoff, nm),
        ):
            if magnitude(value, unit, name) <= 0:
                raise ValueError(f"Lennard-Jones {name} must be positive in {unit}.")
        if type(self.shift) is not bool:
            raise ValueError("Choose shift=True or shift=False for the energy at cutoff.")

    def _ratio6(self, distance: Quantity) -> float:
        r = magnitude(distance, nm, "Pair distance")
        if r <= 0:
            raise ValueError("A pair distance must be positive. Check atom placement.")
        return (self.sigma.to(nm).value / r) ** 6

    def pair_energy(self, distance: Quantity) -> Quantity:
        """Return the molar pair energy, zero for r at or beyond the cutoff."""
        q = self._ratio6(distance)
        if distance >= self.cutoff:
            return 0 * kJ_per_mol
        c = self._ratio6(self.cutoff) if self.shift else 0.0
        return 4 * self.epsilon.to(kJ_per_mol) * (q * (q - 1) - c * (c - 1))

    def pair_force(self, distance: Quantity) -> Quantity:
        """Return the radial force -dU/dr, positive for repulsion."""
        q = self._ratio6(distance)
        if distance >= self.cutoff:
            return 0 * kJ_per_mol / nm
        return 24 * self.epsilon.to(kJ_per_mol) * q * (2 * q - 1) / distance.to(nm)
