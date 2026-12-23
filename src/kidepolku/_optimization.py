"""Checked native geometry optimisation and a repeat energy/gradient evaluation."""

from __future__ import annotations

import hashlib
import math
import re
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import TYPE_CHECKING

from ._engine import fresh, record
from ._isolated import IsolatedPoint
from .bio._graph import Point
from .molecule import Molecule
from .quantum import BOHR_NM, HARTREE_KJ_MOL, QuantumStudy
from .units import Quantity, angstrom, kJ_per_mol, nm
from .xtb import XTB, _coordinates

if TYPE_CHECKING:
    from ._relaxation import GradientBackend
    from .infrared import InfraredSpectrum
    from .vibrations import Vibrations

_TIGHT_GRADIENT = 8e-4  # xTB tight, hartree/bohr


@dataclass(frozen=True)
class Optimization:
    """Verified endpoints, with the original geometry left untouched."""

    directory: Path
    final_study: QuantumStudy
    initial: IsolatedPoint
    final: IsolatedPoint
    iterations: int
    _backend: GradientBackend | None = field(default=None, repr=False, compare=False)

    _receipt: str | None = field(default=None, repr=False, compare=False)

    def frequencies(self, *, directory: str | Path | None = None) -> Vibrations:
        """Calculate harmonic wavenumbers at this endpoint with the same gradient provider."""
        from .vibrations import harmonic

        if self._backend is None:
            raise ValueError(
                "Native xTB frequencies are not validated. Optimize with TBLite, "
                "PySCF, Psi4 or DFTBPlus first."
            )
        return harmonic(self, self._backend, directory)

    def infrared_spectrum(self) -> InfraredSpectrum:
        """Calculate harmonic modes and their integrated IR intensities at this geometry."""
        from ._relaxation import check_profile

        if self._backend is not None:
            check_profile(self.final_study, type(self._backend).__name__, infrared=True)
        return self.frequencies().infrared_spectrum()

    @property
    def molecule(self) -> Molecule:
        """Return the verified optimised structure, in original atom order."""
        return self.final_study.molecule

    def quantum(self, *, method: str, basis: str) -> QuantumStudy:
        """Plan a higher-level single point at fixed geometry, preserving CID and charge."""
        return replace(
            self.final_study,
            method=method,
            basis=basis,
            source=f"{self.final_study.method} optimised geometry, final study {self.final_study.fingerprint}",
        )

    @property
    def energy(self) -> Quantity:
        """Return the fresh single-point energy at the accepted geometry."""
        return self.final.energy

    @property
    def forces(self) -> tuple[Point, ...]:
        """Return the final Cartesian forces in the original site order."""
        return self.final.forces

    @property
    def energy_change(self) -> Quantity:
        """Return the final minus initial energy."""
        return self.final.energy - self.initial.energy

    def export_csv(self, path: str | Path) -> Path:
        """Export the final energy and forces with the single-point CSV schema."""
        return self.final.export_csv(path)


def _geometry(plan: QuantumStudy, raw: bytes) -> Molecule:
    rows = raw.decode("ascii").strip().splitlines()
    if not rows or rows[0] != "$coord" or rows[-1] != "$end":
        raise ValueError("Expected one optimised coord file in bohr.")
    # xTB adds an electronic-state line between the nuclei and $end for ions.
    positions_raw = rows[1:-1]
    if positions_raw and positions_raw[-1].startswith("$eht"):
        state = re.fullmatch(
            r"\$eht\s+charge=([+-]?\d+)\s+unpaired=0", positions_raw.pop().strip()
        )
        if not state or int(state[1]) != plan.charge:
            raise ValueError("Optimised xTB charge or spin differs from the request.")
    elif plan.charge:
        raise ValueError("Missing xTB charge and spin for the optimised ion.")
    positions = _coordinates(plan, positions_raw, fixed=False)
    return Molecule(
        [
            replace(a, position=tuple(x * BOHR_NM * nm for x in xyz))
            for a, xyz in zip(plan.molecule.atoms, positions, strict=True)
        ],
        plan.molecule.bonds,
        source_sha256=hashlib.sha256(raw).hexdigest(),
    )


def _write_xyz(path: Path, molecule: Molecule, method: str = "GFN2-xTB") -> None:
    lines = [str(len(molecule.atoms)), f"{method} optimised geometry in angstrom"]
    for atom in molecule.atoms:
        lines.append(
            atom.symbol + " " + " ".join(repr(q.to(angstrom).value) for q in atom.position)
        )
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def optimize(study: QuantumStudy, backend: XTB, max_steps: int) -> Optimization:
    """Run gradient, optimisation and final gradient in isolated directories."""
    if type(backend) is not XTB or study.method != "GFN2-xTB":
        raise ValueError("Geometry optimisation requires GFN2-xTB and XTB().")
    if type(max_steps) is not int or max_steps <= 0:
        raise ValueError("Provide a positive integer max_steps.")
    if len(study.molecule.atoms) < 2:
        raise ValueError("Optimisation needs at least two nuclei.")
    backend.require()
    out = fresh(backend.directory, "optimize")
    initial = study.run(backend=replace(backend, directory=out / "initial"))
    work = out / "optimization"
    work.mkdir()
    (work / "coord").write_text(study.translate(backend=backend), encoding="ascii")
    text, version, energy = backend._invoke(study, work, max_steps)
    counts = re.findall(r"GEOMETRY OPTIMIZATION CONVERGED AFTER\s+(\d+) ITERATIONS?", text)
    if len(counts) != 1 or not 1 <= int(counts[0]) <= max_steps:
        raise ValueError("Unexpected xTB optimisation iteration count.")
    steps = int(counts[0])
    molecule = _geometry(study, (work / "xtbopt.coord").read_bytes())
    checked = replace(
        study, molecule=molecule, source=f"Optimised from {study.fingerprint}"
    )
    final = checked.run(backend=replace(backend, directory=out / "final"))
    native = final.energy.to(kJ_per_mol).value / HARTREE_KJ_MOL
    # The fresh calculation starts without the optimiser's electronic state.
    if (
        abs(native - energy) > 1e-6
        or native > initial.energy.to(kJ_per_mol).value / HARTREE_KJ_MOL + 1e-7
    ):
        raise ValueError(
            "Final xTB energy disagrees with optimiser or exceeds initial energy."
        )
    gradient = math.hypot(
        *(
            v.to(kJ_per_mol / nm).value * BOHR_NM / HARTREE_KJ_MOL
            for f in final.forces
            for v in f
        )
    )
    if gradient > _TIGHT_GRADIENT:
        raise ValueError("Recomputed xTB gradient exceeds the tight threshold.")
    result = Optimization(out, checked, initial, final, steps)
    record(
        work,
        dict(
            engine="XTB",
            version=version,
            level="tight",
            iterations=steps,
            native_energy_hartree=energy,
            study_sha256=study.fingerprint,
        ),
        (),
    )
    _write_xyz(out / "optimized.xyz", molecule)
    inventories = {
        part.name: hashlib.sha256((part / "provenance.json").read_bytes()).hexdigest()
        for part in (initial.directory, work, final.directory)
    }
    record(
        out,
        dict(
            engine="XTB",
            version=version,
            operation="geometry optimization",
            method=study.method,
            study_sha256=study.fingerprint,
            parameters=study.parameters,
            final_study_sha256=checked.fingerprint,
            iterations=steps,
            max_steps=max_steps,
            level="tight",
            converged=True,
            gradient_norm_hartree_per_bohr=gradient,
            gradient_threshold_hartree_per_bohr=_TIGHT_GRADIENT,
            initial_energy_kJ_mol=initial.energy.value,
            final_energy_kJ_mol=final.energy.value,
            energy_change_kJ_mol=result.energy_change.value,
            component_provenance_sha256=inventories,
        ),
        (),
    )
    return result
