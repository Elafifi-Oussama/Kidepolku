"""Single-site models for simple fluids, truncated and shifted, at 2.5 sigma by default."""

from __future__ import annotations

from dataclasses import dataclass

from .lj import LennardJones
from .units import kJ_per_mol, nm

# Molar gas constant in kJ/(mol K), exact in the SI.
_R = 0.00831446261815324
_VRABEC = (
    "Vrabec, Kedia, Fuchs and Hasse (2006), Mol. Phys. 104, 1509, Table 3, "
    "https://doi.org/10.1080/00268970600556774"
)
_ISHIYAMA = (
    "Ishiyama, Yano and Fujikawa (2004), Phys. Fluids 16, Eq. 10, "
    "https://doi.org/10.1063/1.1763936"
)


@dataclass(frozen=True)
class FluidModel:
    """One spherical site per molecule. Mass in g/mol, sigma in nm, epsilon/kB in K."""

    substance: str
    model: str
    symbol: str
    mass: float
    sigma: float
    epsilon_kelvin: float
    source: str
    cutoff: float | None = None

    def potential(self) -> LennardJones:
        """Return the shifted 12-6 potential with its cutoff at 2.5 sigma."""
        if self.model == "Ishiyama-2004":
            return LennardJones.for_substance("argon")
        return LennardJones(
            self.epsilon_kelvin * _R * kJ_per_mol,
            self.sigma * nm,
            (self.cutoff or 2.5 * self.sigma) * nm,
            shift=True,
        )


# The first model of a substance is its default. The 2006 set was fitted to the
# vapour-liquid equilibrium of the truncated and shifted potential itself.
MODELS = (
    FluidModel("argon", "Ishiyama-2004", "Ar", 39.948, 0.3405, 119.8, _ISHIYAMA),
    FluidModel("argon", "Vrabec-2006", "Ar", 39.948, 0.33916, 137.90, _VRABEC),
    FluidModel("krypton", "Vrabec-2006", "Kr", 83.798, 0.36233, 191.52, _VRABEC),
    FluidModel("xenon", "Vrabec-2006", "Xe", 131.293, 0.39450, 265.78, _VRABEC),
    FluidModel("methane", "Vrabec-2006", "C", 16.043, 0.37241, 175.06, _VRABEC),
)
SUBSTANCES = tuple(dict.fromkeys(m.substance for m in MODELS))


def models(substance: str) -> tuple[FluidModel, ...]:
    """List the models of one substance, default first."""
    return tuple(m for m in MODELS if m.substance == substance)
