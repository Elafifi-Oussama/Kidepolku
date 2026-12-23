"""Analytic pair checks for a single-species 12-6 Lennard-Jones model."""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field, replace
from typing import Self, TypedDict, Unpack

from .molecule import magnitude
from .presets import Preset
from .units import Quantity, kJ_per_mol, nm


@dataclass(frozen=True)
class CutoffAudit:
    """One-sided two-site limits for an energy-shifted, unswitched potential."""

    energy_offset: Quantity
    inside_force: Quantity
    at_cutoff_energy: Quantity
    at_cutoff_force: Quantity
    provenance: dict[str, object]


class _Changes(TypedDict, total=False):
    epsilon: Quantity
    sigma: Quantity
    cutoff: Quantity
    shift: bool


@dataclass(frozen=True)
class LennardJones:
    """Truncate at the cutoff. Optional energy shifting leaves forces unchanged."""

    epsilon: Quantity
    sigma: Quantity
    cutoff: Quantity
    shift: bool = False
    _preset_key: str | None = field(default=None, kw_only=True, repr=False, compare=False)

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
        if self._preset_key is not None and self._preset_key not in _PRESETS:
            raise ValueError("Select a built-in model with LennardJones.for_substance().")

    @classmethod
    def for_substance(cls, substance: str, **changes: Unpack[_Changes]) -> Self:
        """Load a cited 12-6 model, optionally changing individual parameters."""
        key = substance.strip().casefold() if isinstance(substance, str) else ""
        if key not in _PRESETS:
            available = ", ".join(sorted(_PRESETS))
            raise ValueError(
                f"Unknown Lennard-Jones substance {substance!r}. Available: {available}."
            )
        base = _PRESETS[key].defaults
        model = cls(base.epsilon, base.sigma, base.cutoff, base.shift, _preset_key=key)
        return model.with_parameters(**changes)

    def with_parameters(self, **changes: Unpack[_Changes]) -> Self:
        """Return a checked copy. Changing sigma leaves the absolute cutoff fixed."""
        unknown = changes.keys() - self.parameters.keys()
        if unknown:
            raise TypeError(
                f"Unknown Lennard-Jones parameters: {', '.join(sorted(unknown))}."
            )
        return replace(self, **changes)

    @property
    def parameters(self) -> dict[str, Quantity | bool]:
        """Inspect the active values without mutating the model or the catalogue."""
        return {
            "epsilon": self.epsilon,
            "sigma": self.sigma,
            "cutoff": self.cutoff,
            "shift": self.shift,
        }

    @property
    def preset(self) -> Preset[LennardJones] | None:
        """Return the original entry, including its scope and database version."""
        return _PRESETS[self._preset_key] if self._preset_key is not None else None

    @property
    def source(self) -> str | None:
        """Identify the starting model. An explicit manual model has no citation."""
        return self.preset.source if self.preset is not None else None

    @property
    def overrides(self) -> dict[str, Quantity | bool]:
        """Return effective departures from the preset, even after dataclass replacement."""
        if self.preset is None:
            return {}
        defaults = self.preset.defaults.parameters
        return {
            key: value for key, value in self.parameters.items() if value != defaults[key]
        }

    def audit_cutoff(
        self, *, tail: bool, switch_start: Quantity | None = None
    ) -> CutoffAudit:
        """Report the constant energy offset and radial force jump for the portable profile."""
        if switch_start is not None:
            raise ValueError("Switching is unsupported. Do not supply a switch radius.")
        if tail is not False or not self.shift:
            raise ValueError("This audit requires shift=True and tail=False.")
        r = self.cutoff.to(nm)
        eps = self.epsilon.to(kJ_per_mol)
        q = self._ratio6(r)
        settings = {
            "epsilon_kJ_per_mol": eps.value,
            "sigma_nm": self.sigma.to(nm).value,
            "cutoff_nm": r.value,
            "shift": self.shift,
            "tail": tail,
            "switch_start": None,
            "source": self.source,
        }
        digest = hashlib.sha256(json.dumps(settings, sort_keys=True).encode()).hexdigest()
        return CutoffAudit(
            4 * eps * q * (1 - q),
            24 * eps * q * (2 * q - 1) / r,
            self.pair_energy(r),
            self.pair_force(r),
            {**settings, "settings_sha256": digest},
        )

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


_PRESETS = {
    "argon": Preset(
        name="argon-lj-12-6",
        substance="argon",
        database_version="1",
        form="U(r) = 4 epsilon [(sigma/r)^12 - (sigma/r)^6]",
        source=(
            "Ishiyama, Yano and Fujikawa (2004), Phys. Fluids 16, Eq. (10), "
            "https://doi.org/10.1063/1.1763936 (sigma and epsilon/kB)."
        ),
        notes=(
            "Neutral single-species benchmark. Kidepolku rounds 119.8 K times R "
            "to 0.996 kJ/mol and chooses a 2.5 sigma cutoff with energy shifting "
            "and no tail correction. Check phase, cutoff sensitivity and equilibration."
        ),
        defaults=LennardJones(0.996 * kJ_per_mol, 0.3405 * nm, 2.5 * 0.3405 * nm, True),
    ),
}
