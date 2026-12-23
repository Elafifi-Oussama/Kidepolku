"""Double-harmonic integrated intensities from total dipoles at the gradient points."""

from __future__ import annotations

import csv
import hashlib
import json
import math
from dataclasses import dataclass
from importlib import import_module
from pathlib import Path
from typing import Any

from ._engine import fresh, record
from ._relaxation import IR_PROFILES, digest
from .units import Quantity, inverse_cm, km_per_mol
from .vibrations import Vibrations, _sample_name

# SI exact N_A, e and c, CODATA 2022 vacuum permittivity. Molar masses in g/mol.
# The factors 1000 (g/kg) and 1/1000 (km/m) cancel.
_FACTOR = (6.02214076e23 * 1.602176634e-19) ** 2 / (12 * 8.8541878188e-12 * 299792458**2)


@dataclass(frozen=True)
class InfraredSpectrum:
    """Unbroadened harmonic lines, in increasing wavenumber order."""

    directory: Path
    modes: Vibrations
    intensities: tuple[Quantity, ...]

    @property
    def wavenumbers(self) -> tuple[Quantity, ...]:
        """Get the harmonic band positions in inverse centimetres."""
        return self.modes.wavenumbers

    def export_csv(self, path: str | Path) -> Path:
        """Save stick positions and integrated intensities in mode order."""
        file = Path(path)
        with file.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("mode", "wavenumber_cm^-1", "intensity_km_mol^-1"))
            for i, (x, y) in enumerate(
                zip(self.wavenumbers, self.intensities, strict=True), 1
            ):
                writer.writerow((i, x.to(inverse_cm).value, y.to(km_per_mol).value))
        return file

    def plot(self, path: str | Path | None = None) -> Path:
        """Return the saved SVG stick spectrum or export a new copy."""
        default = self.directory / "infrared.svg"
        if path is None:
            return default
        file = Path(path)
        top = max(x.value for x in self.intensities) or 1.0
        left = math.ceil(self.wavenumbers[-1].value / 500) * 500
        lines = [
            '<svg xmlns="http://www.w3.org/2000/svg" width="800" height="420" viewBox="0 0 800 420" font-family="sans-serif" font-size="14" fill="#162e46">',
            "<title>Harmonic infrared stick spectrum</title>",
            '<rect width="800" height="420" fill="white"/>',
            '<text x="84" y="34" font-weight="bold">Integrated IR intensity (km/mol)</text>',
            '<text x="422" y="402" text-anchor="middle">Wavenumber (cm⁻¹)</text>',
        ]
        for i in range(6):
            y = 340.0 - i * 54
            lines += [
                f'<path stroke="#d7e4ea" d="M84 {y}H760"/>',
                f'<text x="75" y="{y + 5}" text-anchor="end">{top * i / 5:.4g}</text>',
                f'<text x="{84 + i * 135.2}" y="366" text-anchor="middle">{left * (5 - i) / 5:g}</text>',
            ]
        for index, (position, intensity) in enumerate(
            zip(self.wavenumbers, self.intensities, strict=True), 1
        ):
            x = 760 - 676 * position.value / left
            y = 340 - 270 * intensity.value / top
            lines.append(
                f'<path d="M{x:.3f} 340V{y:.3f}" stroke="#00796e" stroke-width="3"><title>Mode {index} · {position.value:.3f} cm⁻¹ · {intensity.value:.5g} km/mol</title></path>'
            )
        with file.open("x", encoding="utf-8") as stream:
            stream.write("\n".join([*lines, "</svg>"]) + "\n")
        return file


def _dipole(folder: Path, expected: str) -> list[float]:
    """Bind the total dipole to one ordered gradient and its original files."""
    if digest(folder) != expected:
        raise ValueError("Gradient provenance changed. Recompute the frequencies.")
    data = (folder / "electronic.json").read_bytes()
    receipt = json.loads((folder / "provenance.json").read_bytes())
    if hashlib.sha256(data).hexdigest() != receipt["sha256"]["electronic.json"]:
        raise ValueError("Displaced electronic output changed. Recompute the frequencies.")
    vector = json.loads(data).get("dipole_e_bohr")
    if (
        not isinstance(vector, list)
        or len(vector) != 3
        or any(type(x) not in (int, float) or not math.isfinite(x) for x in vector)
    ):
        raise ValueError(
            "IR needs a finite three-component total dipole in e bohr at every displacement."
        )
    return vector


def _project(np: Any, jacobian: Any, vectors: Any) -> tuple[Any, float]:
    # Rigid translation cannot change the total dipole of a neutral system.
    residual = float(np.max(np.abs(jacobian.reshape(3, -1, 3).sum(axis=1))))
    if not np.isfinite(jacobian).all() or residual > 1e-4:
        raise ValueError("Dipole derivatives violate neutral translation invariance.")
    slopes = jacobian @ vectors.reshape(len(vectors), -1).T
    return _FACTOR * np.sum(slopes**2, axis=0), residual


def infrared(modes: Vibrations, directory: str | Path | None) -> InfraredSpectrum:
    """Reuse the 6N checked gradient calculations and refuse unstable spectra."""
    folder = modes.directory
    if not modes._receipt or digest(folder) != modes._receipt:
        raise ValueError("Changed or missing harmonic record. Recompute the frequencies.")
    info = json.loads((folder / "provenance.json").read_bytes())
    np = import_module("numpy")
    if info["parameters"]["method"] not in IR_PROFILES.get(info["engine"], ()):
        raise ValueError("IR is not validated for this engine and method.")
    vectors = np.array(info["cartesian_modes"])
    if (
        info["parameters"]["charge_number"] != 0
        or not np.array_equal(vectors, modes.vectors)
        or [x.to(inverse_cm).value for x in modes.wavenumbers]
        != info["wavenumbers_cm_inverse"]
    ):
        raise ValueError("Modes do not match the neutral harmonic calculation.")
    if any(w.value <= 0 for w in modes.wavenumbers):
        raise ValueError(
            "Zero or imaginary mode. Inspect the stationary point before computing IR."
        )
    hashes = info["component_provenance_sha256"]

    def sample(index: int, sign: int) -> Any:
        name = _sample_name(index, sign)
        return np.array(_dipole(folder / name, hashes[name]))

    jacobian = np.column_stack(
        [
            (sample(i, 1) - sample(i, -1)) / (2 * info["displacement_bohr"])
            for i in range(vectors.shape[1] * 3)
        ]
    )
    intensities, residual = _project(np, jacobian, vectors)
    root = fresh(folder / "infrared" if directory is None else directory, "infrared")
    result = InfraredSpectrum(
        root, modes, tuple(float(x) * km_per_mol for x in intensities)
    )
    result.export_csv(root / "infrared.csv")
    result.plot(root / "infrared.svg")
    record(
        root,
        dict(
            operation="double-harmonic infrared stick spectrum",
            engine=info["engine"],
            version=info["version"],
            study_sha256=info["study_sha256"],
            frequencies_provenance_sha256=modes._receipt,
            wavenumbers_cm_inverse=info["wavenumbers_cm_inverse"],
            intensities_km_per_mol=intensities.tolist(),
            dipole_derivatives_e=jacobian.tolist(),
            max_translation_residual_e=residual,
            intensity_factor=_FACTOR,
            warnings=modes.warnings,
        ),
        (),
    )
    return result
