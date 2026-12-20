"""The fixed 30.26 K M1 pair from Elafifi's CC BY 4.0 numerical table."""

from __future__ import annotations

import hashlib
import math
from dataclasses import dataclass, field
from importlib.resources import files
from typing import ClassVar, Self

from .molecule import magnitude
from .units import KJ_PER_KCAL, K, Quantity, angstrom, g_per_mol, kJ_per_mol, nm

# The campaign runtime manifest pins the file. The R header defines exact nodes.
FILENAME = "Ne_Hellmann2021_FH2_T30.2600K.table"
SHA256 = "639dc514efc7b966239b6bc0a4b58b9a6831d95d11e40b646287c07b7acbabc5"
DOI = "10.5281/zenodo.22110423"
VERSION = "2.0.0-reviewer"
SECTION = "HELLMANN2021_FH2"
POINTS = 60_000
_INNER = 0.9
_OUTER = 15.0
_STEP = (_OUTER - _INNER) / (POINTS - 1)
# The energy jump between one-based rows 1277 and 1278 has no matching force.
_GAP = 1276


def _parse(data: bytes) -> tuple[tuple[float, float], ...]:
    if len(data) != 4_351_509 or hashlib.sha256(data).hexdigest() != SHA256:
        raise ValueError(
            f"M1 table size or SHA-256 mismatch. Restore {FILENAME} from {DOI}."
        )
    lines = data.decode("ascii").splitlines()
    if (
        lines[:5]
        != [
            "# Hellmann et al. Ne-Ne potential; energy kcal/mol, force kcal/mol/A",
            "# T=30.26 K mass=20.1797 u switch=13.5-15 A",
            SECTION,
            "N 60000 R 0.900000000000 15.000000000000",
            "",
        ]
        or len(lines) != POINTS + 5
    ):
        raise ValueError("Unexpected M1 table header or length.")
    rows = []
    for i, line in enumerate(lines[5:]):
        index, radius, energy, force = line.split()
        if int(index) != i + 1 or not math.isclose(
            float(radius), _INNER + i * _STEP, rel_tol=0, abs_tol=5.1e-12
        ):
            raise ValueError(f"Unexpected M1 grid at row {i + 1}.")
        rows.append((float(energy), float(force)))
    return tuple(rows)


@dataclass(frozen=True)
class NeonHellmann2021:
    """Tabulated Ne–Ne FH2 pair. The source temperature cannot be rescaled."""

    temperature: Quantity
    mass: ClassVar[Quantity] = 20.1797 * g_per_mol
    inner_radius: ClassVar[Quantity] = _INNER * angstrom
    switch_start: ClassVar[Quantity] = 13.5 * angstrom
    cutoff: ClassVar[Quantity] = _OUTER * angstrom
    # Keep dynamics clear of the branch join and its spline neighborhood.
    dynamics_minimum: ClassVar[Quantity] = 1.21 * angstrom
    source: ClassVar[str] = (
        f"O. Elafifi (2026), https://doi.org/{DOI}, v{VERSION}, CC BY 4.0, "
        f"{FILENAME}, SHA-256 {SHA256}. Hellmann et al. (10.1063/5.0047999), "
        "FH2 per 10.1016/j.molliq.2026.129940 Eq. 3."
    )
    _data: bytes = field(init=False, repr=False, compare=False)
    _rows: tuple[tuple[float, float], ...] = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        if magnitude(self.temperature, K, "temperature") != 30.26:
            raise ValueError("M1 is tabulated only at 30.26 K.")
        resource = files("kidepolku").joinpath("data").joinpath(FILENAME)
        data = resource.read_bytes()
        object.__setattr__(self, "_rows", _parse(data))
        object.__setattr__(self, "_data", data)

    @classmethod
    def feynman_hibbs(cls, *, temperature: Quantity) -> Self:
        """Load and verify the original M1 table, already corrected through ℏ²."""
        return cls(temperature)

    @property
    def parameters(self) -> dict[str, object]:
        """Describe the source grid and the narrower domain for dynamics."""
        return dict(
            temperature=self.temperature,
            mass=self.mass,
            order=2,
            inner_radius=self.inner_radius,
            cutoff=self.cutoff,
            switch_start=self.switch_start,
            spacing=_STEP * angstrom,
            points=POINTS,
            grid="R",
            dynamics_minimum=self.dynamics_minimum,
            additional_shift=False,
        )

    @property
    def table(self) -> str:
        """Return the verified ASCII input verbatim for inspection or export."""
        return self._data.decode("ascii")

    def _evaluate(self, distance: Quantity) -> tuple[float, float]:
        r = magnitude(distance, angstrom, "pair distance")
        if not _INNER <= r <= _OUTER:
            raise ValueError("M1 requires a tabulated distance in [0.9, 15] angstrom.")
        if r == _OUTER:
            return self._rows[-1]
        x = (r - _INNER) / _STEP
        i = min(int(x), POINTS - 2)
        t = x - i
        if i == _GAP:
            # Accept the file's rounded display of either bounding node.
            if math.isclose(r, _INNER + i * _STEP, rel_tol=0, abs_tol=5e-13):
                return self._rows[i]
            if math.isclose(r, _INNER + (i + 1) * _STEP, rel_tol=0, abs_tol=5e-13):
                return self._rows[i + 1]
            raise ValueError("M1 energy jump near 1.2 angstrom between rows 1277 and 1278.")
        # Cubic Hermite in r. The endpoint slopes are minus the supplied forces.
        u0, f0 = self._rows[i]
        u1, f1 = self._rows[i + 1]
        slope = (u1 - u0) / _STEP
        a = 3 * slope + 2 * f0 + f1
        b = -2 * slope - f0 - f1
        energy = u0 + _STEP * t * (-f0 + t * (a + t * b))
        force = f0 - t * (2 * a + 3 * t * b)
        return energy, force

    def pair_energy(self, distance: Quantity) -> Quantity:
        """Energy in kJ/mol of pairs on the supported source intervals."""
        return self._evaluate(distance)[0] * KJ_PER_KCAL * kJ_per_mol

    def pair_force(self, distance: Quantity) -> Quantity:
        """Outward radial force −dE/dr in kJ/(mol nm)."""
        return (self._evaluate(distance)[1] * KJ_PER_KCAL * kJ_per_mol / angstrom).to(
            kJ_per_mol / nm
        )
