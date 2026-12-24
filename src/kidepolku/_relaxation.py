"""Small-molecule BFGS using the checked single-point interfaces in atomic units."""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import replace
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import Any

from ._engine import fresh, record
from ._isolated import IsolatedPoint
from ._optimization import Optimization, _write_xyz
from .dftbplus import DFTBPlus
from .psi4_backend import Psi4
from .pyscf_backend import PySCF
from .quantum import BOHR_NM, HARTREE_KJ_MOL, QuantumStudy
from .tblite_backend import TBLite
from .units import kJ_per_mol, nm

GradientBackend = PySCF | Psi4 | TBLite | DFTBPlus
PROFILES = {
    "PySCF": ("RHF",),
    "Psi4": ("RHF",),
    "TBLite": ("GFN1-xTB", "GFN2-xTB"),
    "DFTBPlus": ("SCC-DFTB",),
}
IR_PROFILES = {**PROFILES, "TBLite": ("GFN2-xTB",)}
GTOL = 1e-6  # Euclidean norm in hartree/bohr


def check_profile(study: QuantumStudy, engine: str, *, infrared: bool = False) -> None:
    """Check the shared subset before starting any electronic calculation."""
    if study.solvent:
        raise ValueError(
            "ALPB supports native XTB optimization only. No harmonic or IR profile."
        )
    if study.method not in PROFILES.get(engine, ()):
        raise ValueError(
            "Choose RHF with PySCF or Psi4, GFN1/2-xTB with TBLite, or SCC-DFTB with DFTBPlus."
        )
    if infrared and study.method not in IR_PROFILES.get(engine, ()):
        raise ValueError(
            "IR is not validated for GFN1-xTB. Choose a supported method explicitly."
        )
    if not 2 <= len(study.centers) <= 12 or study.charge != 0:
        raise ValueError(
            "BFGS and harmonic frequencies require a neutral singlet with 2 to 12 atoms."
        )


def at_positions(study: QuantumStudy, positions: Any) -> QuantumStudy:
    """Carry the atom order, bonds, mass overrides and PubChem checks to new positions."""
    atoms = [
        replace(atom, position=tuple(float(v) * BOHR_NM * nm for v in point))
        for atom, point in zip(study.molecule.atoms, positions.reshape(-1, 3), strict=True)
    ]
    return replace(
        study,
        molecule=replace(study.molecule, atoms=atoms, source_sha256=None),
        source=f"Displaced from {study.fingerprint}",
    )


def gradient(point: IsolatedPoint) -> list[float]:
    """Recover the ordered gradient in hartree/bohr from the public force convention."""
    return [
        -component.to(kJ_per_mol / nm).value * BOHR_NM / HARTREE_KJ_MOL
        for row in point.forces
        for component in row
    ]


def provider_id(folder: Path) -> dict[str, str]:
    """Identify an engine build throughout a sequence of gradient evaluations."""
    data = json.loads((folder / "provenance.json").read_bytes())
    identity = {"engine": data["engine"], "version": data["version"]}
    command = folder / "command.json"
    if command.is_file():
        identity["executable_sha256"] = json.loads(command.read_bytes())[
            "executable_sha256"
        ]
    return identity


def digest(folder: Path) -> str:
    """Link one calculation to its input, output and native file inventory."""
    return hashlib.sha256((folder / "provenance.json").read_bytes()).hexdigest()


def relax(study: QuantumStudy, backend: GradientBackend, max_steps: int) -> Optimization:
    """Use a fresh SCF at every trial and independently re-evaluate the endpoint."""
    engine = type(backend).__name__
    check_profile(study, engine)
    if type(max_steps) is not int or max_steps < 1:
        raise ValueError("Provide a positive integer max_steps.")
    study.translate(backend=backend)
    backend.require()
    if isinstance(backend, DFTBPlus):
        backend.check_data(study)
    try:
        np = import_module("numpy")
        minimize = import_module("scipy.optimize").minimize
    except ImportError as exc:
        raise RuntimeError(
            "Install kidepolku[vibrations] for geometry optimization."
        ) from exc

    root = fresh(backend.directory, "optimize")
    initial = study.run(backend=replace(backend, directory=root / "initial"))
    provider = provider_id(initial.directory)
    hashes = {"initial": digest(initial.directory)}
    x0 = np.array([p for _, p in study.centers]).ravel()

    def evaluate(current: QuantumStudy, name: str) -> IsolatedPoint:
        point = current.run(backend=replace(backend, directory=root / name))
        if provider_id(point.directory) != provider:
            raise ValueError("Gradient provider changed during geometry optimization.")
        hashes[name] = digest(point.directory)
        return point

    def objective(x: Any) -> tuple[float, Any]:
        point = (
            initial
            if np.array_equal(x, x0)
            else evaluate(at_positions(study, x), f"trial-{len(hashes):04d}")
        )
        return point.energy.value / HARTREE_KJ_MOL, np.array(gradient(point))

    solution = minimize(
        objective,
        x0,
        method="BFGS",
        jac=True,
        options=dict(maxiter=max_steps, gtol=GTOL, norm=2),
    )
    if not solution.success or not math.isfinite(solution.fun):
        raise RuntimeError(f"BFGS did not converge. {solution.message} Inspect {root}.")
    checked = replace(
        at_positions(study, solution.x), source=f"Optimised from {study.fingerprint}"
    )
    final = evaluate(checked, "final")
    norm = math.hypot(*gradient(final))
    if (
        norm > GTOL
        or abs(final.energy.value / HARTREE_KJ_MOL - solution.fun) > 1e-8
        or final.energy.value > initial.energy.value + 1e-8 * HARTREE_KJ_MOL
    ):
        raise ValueError("Repeated endpoint failed the gradient or energy check.")
    result = Optimization(root, checked, initial, final, int(solution.nit), backend)
    _write_xyz(root / "optimized.xyz", result.molecule, study.method)
    record(
        root,
        dict(
            **provider,
            operation="geometry optimization",
            optimizer="Cartesian BFGS",
            scipy=version("scipy"),
            numpy=version("numpy"),
            method=study.method,
            study_sha256=study.fingerprint,
            parameters=study.parameters,
            final_study_sha256=checked.fingerprint,
            iterations=result.iterations,
            max_steps=max_steps,
            converged=True,
            gradient_norm_hartree_per_bohr=norm,
            gradient_threshold_hartree_per_bohr=GTOL,
            initial_energy_kJ_mol=initial.energy.value,
            final_energy_kJ_mol=final.energy.value,
            energy_change_kJ_mol=result.energy_change.value,
            component_provenance_sha256=hashes,
        ),
        (),
    )
    return replace(result, _receipt=digest(root))
