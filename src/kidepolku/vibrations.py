"""Harmonic wavenumbers from central differences of ordered molecular gradients."""

from __future__ import annotations

import csv
import json
import math
from dataclasses import dataclass, field, replace
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import TYPE_CHECKING, Any

from ._engine import fresh, record
from ._optimization import Optimization
from ._relaxation import (
    GTOL,
    GradientBackend,
    at_positions,
    check_profile,
    digest,
    gradient,
    provider_id,
)
from .quantum import BOHR_NM, HARTREE_KJ_MOL, QuantumStudy
from .units import Quantity, g_per_mol, inverse_cm

if TYPE_CHECKING:
    from .infrared import InfraredSpectrum

# Principal isotopes, rounded to six decimals as in PySCF data.elements.COMMON_ISOTOPE_MASSES.
_MASSES = {"H": 1.007825, "C": 12.0, "N": 14.003074, "O": 15.994915, "F": 18.998403}
_STEP = 0.001  # bohr
# Eh/bohr² divided by g/mol gives angular frequency squared in SI after conversion.
_SCALE = math.sqrt(HARTREE_KJ_MOL * 1e6) / (BOHR_NM * 1e-9) / (2 * math.pi * 29979245800)


@dataclass(frozen=True)
class Vibrations:
    """Harmonic wavenumbers in cm^-1. Negative entries mark imaginary modes."""

    directory: Path
    wavenumbers: tuple[Quantity, ...]
    masses: tuple[Quantity, ...]
    linear: bool
    warnings: tuple[str, ...]
    # One mass-normalized Cartesian vector per atom, in (g/mol)^(-1/2).
    vectors: tuple[tuple[tuple[float, float, float], ...], ...] = field(
        default=(), repr=False
    )
    _receipt: str | None = field(default=None, repr=False, compare=False)

    def infrared_spectrum(self, *, directory: str | Path | None = None) -> InfraredSpectrum:
        """Project the saved dipole derivatives onto these modes without another SCF."""
        from .infrared import infrared

        return infrared(self, directory)

    @property
    def imaginary_modes(self) -> tuple[int, ...]:
        """Return one-based mode indices with negative curvature."""
        return tuple(i for i, value in enumerate(self.wavenumbers, 1) if value.value < 0)

    def export_csv(self, path: str | Path) -> Path:
        """Write one signed wavenumber per mode and label imaginary modes explicitly."""
        file = Path(path)
        with file.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("mode", "wavenumber_cm^-1", "imaginary"))
            for i, value in enumerate(self.wavenumbers, 1):
                writer.writerow((i, value.to(inverse_cm).value, value.value < 0))
        return file


def _basis(np: Any, positions: Any, masses: Any) -> tuple[bool, Any]:
    """Project out the mass-weighted translations and independent rotations."""
    centered = positions - np.average(positions, axis=0, weights=masses)
    weight = np.sqrt(masses[:, None])
    translations = [(weight * axis).ravel() for axis in np.eye(3)]
    rotations = [(weight * np.cross(axis, centered)).ravel() for axis in np.eye(3)]
    _, singular, axes = np.linalg.svd(rotations, full_matrices=False)
    ratio = singular[-1] / singular[0]
    if 1e-8 < ratio < 1e-4:
        raise ValueError(
            "Near-linear geometry. Cannot reliably separate rotations from vibrations."
        )
    linear = bool(ratio <= 1e-8)
    rigid = np.vstack([translations, axes[: 2 if linear else 3]])
    q, _ = np.linalg.qr(rigid.T, mode="complete")
    return linear, q[:, len(rigid) :]


def _modes(
    np: Any, raw: Any, masses: Any, basis: Any
) -> tuple[list[float], float, float, Any]:
    """Validate Cartesian derivatives before symmetrizing and mass weighting."""
    asymmetry = float(np.max(np.abs(raw - raw.T)))
    translation = float(np.max(np.abs(raw.reshape(len(masses), 3, -1).sum(axis=0))))
    if not np.isfinite(raw).all() or max(asymmetry, translation) > 1e-4:
        raise ValueError(
            "Unreliable Hessian. Check finite differences, symmetry and translation invariance."
        )
    weight = np.repeat(masses**-0.5, 3)
    weighted = (raw + raw.T) * 0.5 * np.outer(weight, weight)
    curvature, internal = np.linalg.eigh(basis.T @ weighted @ basis)
    # Back-transform the mass-weighted eigenvectors to the original Cartesian frame.
    vectors = ((basis @ internal).T * weight).reshape(len(curvature), len(masses), 3)
    values = np.sign(curvature) * np.sqrt(abs(curvature)) * _SCALE
    return values.tolist(), asymmetry, translation, vectors


def _masses(study: QuantumStudy) -> list[float]:
    return [
        a.mass.to(g_per_mol).value if a.mass is not None else _MASSES[a.symbol]
        for a in study.molecule.atoms
    ]


def _sample_name(index: int, sign: int) -> str:
    return f"atom-{index // 3 + 1}-{'xyz'[index % 3]}-{'plus' if sign > 0 else 'minus'}"


def harmonic(
    opt: Optimization, backend: GradientBackend, directory: str | Path | None
) -> Vibrations:
    """Require a verified stationary endpoint and retain all 6N gradient receipts."""
    study = opt.final_study
    engine = type(backend).__name__
    check_profile(study, engine)
    if digest(opt.directory) != opt._receipt:
        raise ValueError("Changed optimization endpoint record. Optimize again.")
    parent = json.loads((opt.directory / "provenance.json").read_bytes())
    if (
        parent.get("converged") is not True
        or parent.get("engine") != engine
        or parent.get("final_study_sha256") != study.fingerprint
        or parent["component_provenance_sha256"]["final"] != digest(opt.final.directory)
        or parent["gradient_norm_hartree_per_bohr"] > GTOL
        or math.hypot(*gradient(opt.final)) > GTOL
    ):
        raise ValueError("Changed or unconverged optimization endpoint. Optimize again.")
    provider = provider_id(opt.final.directory)
    if any(parent.get(k) != v for k, v in provider.items()):
        raise ValueError("Changed endpoint provider. Optimize again.")
    np = import_module("numpy")
    positions = np.array([p for _, p in study.centers])
    masses = np.array(_masses(study), dtype=float)
    linear, basis = _basis(np, positions, masses)
    root = fresh(
        opt.directory / "frequencies" if directory is None else directory, "frequencies"
    )
    hashes: dict[str, str] = {}

    def sample(index: int, sign: int) -> Any:
        moved = positions.copy()
        moved.flat[index] += sign * _STEP
        name = _sample_name(index, sign)
        point = at_positions(study, moved).run(
            backend=replace(backend, directory=root / name)
        )
        if provider_id(point.directory) != provider:
            raise ValueError("Gradient provider changed during frequency calculation.")
        hashes[name] = digest(point.directory)
        return np.array(gradient(point))

    raw = np.column_stack(
        [(sample(i, 1) - sample(i, -1)) / (2 * _STEP) for i in range(positions.size)]
    )
    (root / "hessian.json").write_text(
        json.dumps(
            dict(unit="hartree/bohr^2", order="atom-major xyz", raw=raw.tolist()),
            allow_nan=False,
            indent=2,
        )
        + "\n"
    )
    values, asymmetry, translation, vectors = _modes(np, raw, masses, basis)
    warnings = []
    if min(values) < 0:
        warnings.append(
            "Imaginary modes detected. Do not assume a minimum. Inspect the geometry and numerical convergence."
        )
    if any(abs(v) < 30 for v in values):
        warnings.append(
            "A mode below 30 cm^-1 in magnitude is sensitive to numerical error and anharmonicity."
        )
    result = Vibrations(
        root,
        tuple(x * inverse_cm for x in values),
        tuple(float(m) * g_per_mol for m in masses),
        linear,
        tuple(warnings),
        tuple(
            tuple((float(x), float(y), float(z)) for x, y, z in mode) for mode in vectors
        ),
    )
    result.export_csv(root / "frequencies.csv")
    record(
        root,
        dict(
            **provider,
            operation="harmonic frequencies",
            study_sha256=study.fingerprint,
            optimization_provenance_sha256=opt._receipt,
            parameters=study.parameters,
            method="central gradient differences, symmetric mass-weighted Hessian, rigid motion projection",
            numpy=version("numpy"),
            displacement_bohr=_STEP,
            linear=linear,
            rigid_modes=5 if linear else 6,
            masses_g_per_mol=masses.tolist(),
            mass_sources=[
                "explicit" if a.mass is not None else "principal isotope"
                for a in study.molecule.atoms
            ],
            max_asymmetry_hartree_per_bohr2=asymmetry,
            translation_residual_hartree_per_bohr2=translation,
            wavenumbers_cm_inverse=values,
            cartesian_modes=result.vectors,
            mode_unit="(g/mol)^(-1/2)",
            normalization="sum over atoms of mass times squared displacement equals one",
            imaginary_modes=result.imaginary_modes,
            warnings=warnings,
            component_provenance_sha256=hashes,
        ),
        (),
    )
    return replace(result, _receipt=digest(root))
