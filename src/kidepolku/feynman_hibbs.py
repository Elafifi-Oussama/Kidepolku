"""Fixed-temperature quadratic Feynman–Hibbs correction of a 12–6 pair."""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace
from typing import Self, TypedDict, Unpack

from .lj import LennardJones
from .molecule import magnitude
from .presets import Preset
from .units import K, Quantity, g_per_mol, kJ_per_mol, nm

# Exact SI definitions. Convert molar mass in g/mol to kg per pair coordinate.
_HBAR = 6.62607015e-34 / (2 * math.pi)
_KB = 1.380649e-23
_NA = 6.02214076e23
_METHOD = "Rodríguez-Cantano et al. (2016), Eqs. (6)–(8), https://doi.org/10.1021/acs.jpca.6b01926"
_FORM = "FH2 = LJ + hbar^2/(24 mu k_B T) * (LJ'' + 2 LJ'/r)"
_LIMITS = (
    "Fixed-temperature FH2 of the smooth 12-6 pair, then cut and optionally shift. "
    "No tail or quantum thermodynamic estimator. Review low T, light masses and the core."
)


class _PresetChanges(TypedDict, total=False):
    epsilon: Quantity
    sigma: Quantity
    cutoff: Quantity
    shift: bool
    reduced_mass: Quantity


class _Changes(_PresetChanges, total=False):
    temperature: Quantity
    order: int


@dataclass(frozen=True)
class FeynmanHibbsLennardJones:
    """Use order=2 for the term proportional to hbar squared, with a molar reduced mass."""

    epsilon: Quantity
    sigma: Quantity
    cutoff: Quantity
    temperature: Quantity
    reduced_mass: Quantity
    order: int = 2
    shift: bool = True
    _reference: Preset[FeynmanHibbsLennardJones] | None = field(
        default=None, kw_only=True, repr=False, compare=False
    )

    def __post_init__(self) -> None:
        LennardJones(self.epsilon, self.sigma, self.cutoff, self.shift)
        if type(self.order) is not int or self.order != 2:
            raise ValueError(
                "Only order=2 (quadratic FH2, through hbar squared) is supported."
            )
        if (
            magnitude(self.temperature, K, "temperature") <= 0
            or magnitude(self.reduced_mass, g_per_mol, "reduced_mass") <= 0
        ):
            raise ValueError("FH2 needs positive temperature and reduced_mass.")
        if self.cutoff <= self.sigma:
            raise ValueError("Set the FH2 cutoff beyond sigma.")
        # Heuristic validity screen, not a phase diagram or a convergence guarantee.
        if 132 * self.coefficient.to(nm**2).value > 0.1 * self.sigma.to(nm).value ** 2:
            raise ValueError(
                "FH2 correction exceeds 10% of the repulsive term at sigma. "
                "Review low temperature, light reduced mass or small sigma."
            )

    @classmethod
    def for_substance(
        cls,
        substance: str,
        *,
        temperature: Quantity,
        order: int = 2,
        **changes: Unpack[_PresetChanges],
    ) -> Self:
        """Reuse the cited argon LJ parameters at the researcher's chosen temperature."""
        if not isinstance(substance, str) or substance.strip().casefold() != "argon":
            raise ValueError(f"Unknown FH2 substance {substance!r}. Available: argon.")
        lj = LennardJones.for_substance("argon")
        defaults = cls(
            lj.epsilon,
            lj.sigma,
            lj.cutoff,
            temperature,
            39.948 / 2 * g_per_mol,
            order,
            lj.shift,
        )
        reference: Preset[FeynmanHibbsLennardJones] = Preset(
            "argon-fh2-lj-12-6",
            "argon",
            "1",
            _FORM,
            f"{_METHOD}. LJ parameters: {lj.source} Reduced molar mass = 39.948/2 g/mol (argon benchmark).",
            _LIMITS,
            defaults,
        )
        return replace(defaults, _reference=reference).with_parameters(**changes)

    @property
    def preset(self) -> Preset[FeynmanHibbsLennardJones] | None:
        """Original parameters including the initially selected temperature."""
        return self._reference

    @property
    def source(self) -> str:
        """Distinguish a model citation from the source of the parameter values."""
        return (
            self.preset.source if self.preset else f"{_METHOD}. User-specified parameters."
        )

    @property
    def limits(self) -> str:
        """Scope of the approximation."""
        return _LIMITS

    @property
    def parameters(self) -> dict[str, Quantity | int]:
        """Active settings with explicit units."""
        return dict(
            epsilon=self.epsilon,
            sigma=self.sigma,
            cutoff=self.cutoff,
            temperature=self.temperature,
            reduced_mass=self.reduced_mass,
            order=self.order,
            shift=self.shift,
        )

    @property
    def overrides(self) -> dict[str, Quantity | int]:
        """Net changes since preset selection."""
        if self.preset is None:
            return {}
        base = self.preset.defaults.parameters
        return {key: value for key, value in self.parameters.items() if value != base[key]}

    def with_parameters(self, **changes: Unpack[_Changes]) -> Self:
        """Return a checked copy without mutating the reference."""
        unknown = changes.keys() - self.parameters.keys()
        if unknown:
            raise TypeError(f"Unknown FH2 parameters: {sorted(unknown)}")
        return replace(self, **changes)

    @property
    def coefficient(self) -> Quantity:
        """Return hbar squared divided by 24 mu k_B T in nm²."""
        mass = self.reduced_mass.to(g_per_mol).value * 1e-3 / _NA
        return (_HBAR**2 * 1e18 / (24 * _KB) / mass / self.temperature.to(K).value) * nm**2

    @property
    def inner_radius(self) -> Quantity:
        """Lower bound of the evaluated domain, including the native table."""
        return 0.65 * self.sigma

    def _raw(self, r: float) -> tuple[float, float]:
        # r in nm. For r^-n the radial Laplacian supplies n(n-1) r^(-n-2).
        q = (self.sigma.to(nm).value / r) ** 6
        d = self.coefficient.value / (r * r)
        scale = 4 * self.epsilon.to(kJ_per_mol).value * q
        energy = scale * (q - 1 + d * (132 * q - 30))
        force = scale / r * (12 * q - 6 + d * (14 * 132 * q - 8 * 30))
        return energy, force

    def _inside(self, r: float) -> tuple[float, float]:
        """Energy and force just inside the truncation, in kJ/mol and kJ/(mol nm)."""
        energy, force = self._raw(r)
        if self.shift:
            energy -= self._raw(self.cutoff.to(nm).value)[0]
        return energy, force

    def _pair(self, distance: Quantity) -> tuple[float, float]:
        r = magnitude(distance, nm, "Pair distance")
        if distance < self.inner_radius:
            raise ValueError(
                "FH2 is not evaluated inside the repulsive core below 0.65 sigma."
            )
        # Treat cutoff roundoff (e.g. 2.5 * 0.3405 vs 0.85125) as the boundary.
        cutoff = self.cutoff.to(nm).value
        if r >= cutoff or math.isclose(r, cutoff, rel_tol=1e-15):
            return 0.0, 0.0
        return self._inside(r)

    def pair_energy(self, distance: Quantity) -> Quantity:
        """Potential energy per mole of pairs, zero at and beyond the cutoff."""
        return self._pair(distance)[0] * kJ_per_mol

    def pair_force(self, distance: Quantity) -> Quantity:
        """Radial force, positive for repulsion, zero at and beyond the cutoff."""
        return self._pair(distance)[1] * kJ_per_mol / nm
