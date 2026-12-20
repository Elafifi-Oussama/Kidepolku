"""The tabulated 30.26 K neon pair and optional classical Ne3 overlay."""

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


# External artifacts in the owner's reviewer package. See docs/NEON_M3.md.
PLUGIN = "binary/neon3bplugin.so"
PARAMS = "parameters/Ne.atm.params"
PLUGIN_SHA256 = "3666fb984740936774aa2c349c1b1a1b265f00ff22f04afbe8f7817da6ddc6a5"
PARAMS_SHA256 = "d8af3f5723330e5a2714d2e1f0d4db8cb44941985236e22209c2058842c4b103"
# Ne.atm.params schema 1 and the campaign's in.nvt.m3 settings in real units.
ATM_STYLE = "neon3b/damped-atm"
SHORT_STYLE = "neon3b/short"
NU = 12248.0 * K * angstrom**9
DAMPING = 2.3718558448493 / angstrom
EDGE = (19 * angstrom, 20 * angstrom)
GEOMETRIC = (9 * angstrom, 10 * angstrom)
PERIMETER = (19 * angstrom, 20 * angstrom)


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
    """Fixed Ne–Ne FH2 pair with an optional classical Ne3 overlay."""

    temperature: Quantity
    three_body: bool = field(default=False, kw_only=True)
    mass: ClassVar[Quantity] = 20.1797 * g_per_mol
    inner_radius: ClassVar[Quantity] = _INNER * angstrom
    switch_start: ClassVar[Quantity] = 13.5 * angstrom
    cutoff: ClassVar[Quantity] = _OUTER * angstrom
    # Keep dynamics clear of the branch join and its spline neighborhood.
    dynamics_minimum: ClassVar[Quantity] = 1.21 * angstrom
    _pair_source: ClassVar[str] = (
        f"O. Elafifi (2026), https://doi.org/{DOI}, v{VERSION}, CC BY 4.0, "
        f"{FILENAME}, SHA-256 {SHA256}. Hellmann et al. (10.1063/5.0047999), "
        "FH2 per 10.1016/j.molliq.2026.129940 Eq. 3."
    )
    _data: bytes = field(init=False, repr=False, compare=False)
    _rows: tuple[tuple[float, float], ...] = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        if type(self.three_body) is not bool:
            raise ValueError("Choose three_body=True for M3 or False for M1.")
        if magnitude(self.temperature, K, "temperature") != 30.26:
            raise ValueError("M1 is tabulated only at 30.26 K.")
        resource = files("kidepolku").joinpath("data").joinpath(FILENAME)
        data = resource.read_bytes()
        object.__setattr__(self, "_rows", _parse(data))
        object.__setattr__(self, "_data", data)

    @classmethod
    def feynman_hibbs(cls, *, temperature: Quantity, three_body: bool = False) -> Self:
        """Verify the M1 table (ℏ²). Select M3 with three_body=True."""
        return cls(temperature, three_body=three_body)

    @property
    def model(self) -> str:
        """Article model identifier."""
        return "M3" if self.three_body else "M1"

    @property
    def source(self) -> str:
        """Identify the pair data and any separately licensed plugin."""
        if not self.three_body:
            return self._pair_source
        return (
            f"{self._pair_source} M3 adds classical Ne3 (10.1063/5.0324867). "
            f"External GPL-2.0-only {PLUGIN} SHA-256 {PLUGIN_SHA256}, "
            f"{PARAMS} SHA-256 {PARAMS_SHA256}."
        )

    @property
    def parameters(self) -> dict[str, object]:
        """Describe the source grid and the narrower domain for dynamics."""
        values: dict[str, object] = dict(
            model=self.model,
            three_body=self.three_body,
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

        if self.three_body:
            values.update(
                ne3_fh=False,
                atm_nu=NU,
                damping_b=DAMPING,
                atm_edge_switch=EDGE,
                atm_geometric_switch=GEOMETRIC,
                short_perimeter_switch=PERIMETER,
                styles=(ATM_STYLE, SHORT_STYLE),
            )
        return values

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
        """M1 pair component only, including when M3 is selected, in kJ/mol."""
        return self._evaluate(distance)[0] * KJ_PER_KCAL * kJ_per_mol

    def pair_force(self, distance: Quantity) -> Quantity:
        """Outward pair force only, in kJ/(mol nm). Ne3 requires three positions."""
        return (self._evaluate(distance)[1] * KJ_PER_KCAL * kJ_per_mol / angstrom).to(
            kJ_per_mol / nm
        )
