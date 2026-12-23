"""One fixed-geometry electronic structure request, shared by local providers."""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass
from itertools import combinations
from typing import TYPE_CHECKING

from ._engine import fresh, record
from ._isolated import IsolatedPoint
from .molecule import Molecule
from .units import kJ_per_mol, nm

if TYPE_CHECKING:
    from .nwchem import NWChem
    from .pyscf_backend import PySCF

# CODATA 2022 and the exact SI Avogadro constant. Both providers receive bohr.
BOHR_NM = 0.0529177210544
HARTREE_KJ_MOL = 4.3597447222060e-18 * 6.02214076e23 / 1000
_CHARGES = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9}
Vector = tuple[float, float, float]


@dataclass(frozen=True)
class ElectronicOutput:
    """One converged total energy in hartree and ordered derivatives in hartree/bohr."""

    version: str
    energy: float
    gradient: tuple[Vector, ...]


@dataclass(frozen=True)
class QuantumStudy:
    """Isolated closed-shell calculation with explicit integer charge number and spin."""

    molecule: Molecule
    method: str
    basis: str
    charge: int
    multiplicity: int
    source: str = "User Cartesian geometry"

    def __post_init__(self) -> None:
        if not isinstance(self.molecule, Molecule):
            raise ValueError("Provide a single molecule.")
        if not isinstance(self.method, str) or self.method.upper() not in ("RHF", "PBE0"):
            raise ValueError("Choose RHF or PBE0 for this closed-shell calculation.")
        if not isinstance(self.basis, str) or self.basis.upper() not in ("STO-3G", "6-31G"):
            raise ValueError("Choose STO-3G or 6-31G. No basis substitution.")
        object.__setattr__(self, "method", self.method.upper())
        object.__setattr__(self, "basis", self.basis.upper())
        if type(self.charge) is not int:
            raise ValueError("Use an integer charge number in units of e.")
        if type(self.multiplicity) is not int or self.multiplicity != 1:
            raise ValueError("Only multiplicity=1 (closed-shell singlet) is supported.")
        atoms = self.molecule.atoms
        if any(a.symbol not in _CHARGES for a in atoms):
            raise ValueError("This molecular profile supports H, C, N, O and F only.")
        if any(a.charge is not None for a in atoms):
            raise ValueError(
                "Provide geometry without per-site charges. Set the total charge number."
            )
        if self.electrons < 2 or self.electrons % 2:
            raise ValueError("A closed-shell singlet needs a positive even electron count.")
        # Number of spatial orbitals for the supported H and second-row bases.
        hydrogen, heavy = (1, 5) if self.basis == "STO-3G" else (2, 9)
        capacity = sum(hydrogen if a.symbol == "H" else heavy for a in atoms)
        if self.electrons > 2 * capacity:
            raise ValueError("Too many electrons for this basis.")
        points = [a.coordinates_nm() for a in atoms]
        if any(math.dist(a, b) < 0.01 for a, b in combinations(points, 2)):
            raise ValueError("Nuclei closer than 0.01 nm. Check coordinates and units.")

    @property
    def electrons(self) -> int:
        """Return the number of electrons after applying the total charge."""
        return sum(_CHARGES[a.symbol] for a in self.molecule.atoms) - self.charge

    @property
    def centers(self) -> tuple[tuple[str, Vector], ...]:
        """Ordered nuclear symbols and Cartesian coordinates in bohr."""
        centers = []
        for a in self.molecule.atoms:
            x, y, z = a.coordinates_nm()
            centers.append((a.symbol, (x / BOHR_NM, y / BOHR_NM, z / BOHR_NM)))
        return tuple(centers)

    @property
    def parameters(self) -> dict[str, object]:
        """Expose the exact model and input geometry before any execution."""
        return dict(
            method=self.method,
            basis=self.basis,
            charge_number=self.charge,
            multiplicity=self.multiplicity,
            electrons=self.electrons,
            source=self.source,
            source_sha256=self.molecule.source_sha256,
            coordinates_nm=[(a.symbol, a.coordinates_nm()) for a in self.molecule.atoms],
            scope="isolated closed-shell single point, fixed nuclei, total energy including nuclear repulsion",
        )

    @property
    def fingerprint(self) -> str:
        """Hash the common scientific request before provider translation."""
        raw = json.dumps(
            self.parameters, sort_keys=True, allow_nan=False, separators=(",", ":")
        )
        return hashlib.sha256(raw.encode("utf-8")).hexdigest()

    def translate(self, *, backend: PySCF | NWChem) -> str:
        """Show the exact local input without installing or launching a provider."""
        from .nwchem import NWChem
        from .pyscf_backend import PySCF

        if type(backend) not in (PySCF, NWChem):
            raise ValueError("Choose PySCF or NWChem for a quantum single point.")
        return backend.translate(self)

    def run(self, *, backend: PySCF | NWChem) -> IsolatedPoint:
        """Evaluate one fixed geometry, preserving native output and mapped forces."""
        deck = self.translate(backend=backend)
        backend.require()
        out = fresh(backend.directory, "quantum")
        (out / backend.input_name).write_text(deck, encoding="utf-8")
        raw = backend.evaluate(self, out)
        if len(raw.gradient) != len(self.centers) or any(
            len(row) != 3 for row in raw.gradient
        ):
            raise ValueError("Incomplete gradient. Expected one Cartesian vector per atom.")
        energy = (raw.energy * HARTREE_KJ_MOL) * kJ_per_mol
        scale = -(HARTREE_KJ_MOL / BOHR_NM) * (kJ_per_mol / nm)
        forces = tuple((x * scale, y * scale, z * scale) for x, y, z in raw.gradient)
        ids = tuple(range(1, len(forces) + 1))
        (out / "electronic.json").write_text(
            json.dumps(
                dict(
                    total_energy_hartree=raw.energy,
                    gradient_hartree_per_bohr=raw.gradient,
                    centers_bohr=self.centers,
                ),
                allow_nan=False,
                indent=2,
            )
            + "\n"
        )
        result = IsolatedPoint(out, ids, energy, forces)
        record(
            out,
            dict(
                engine=type(backend).__name__,
                version=raw.version,
                parameters=self.parameters,
                study_sha256=self.fingerprint,
                input=backend.input_name,
                converged=True,
                atom_maps=ids,
                bohr_nm=BOHR_NM,
                hartree_kJ_mol=HARTREE_KJ_MOL,
                energy_kJ_mol=energy.value,
                forces_kJ_mol_nm=[[v.value for v in row] for row in forces],
                force_convention="negative total energy gradient in input atom order",
            ),
            (),
        )
        return result
