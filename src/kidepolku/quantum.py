"""One electronic structure request shared by local providers."""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import asdict, dataclass, replace
from itertools import combinations
from typing import TYPE_CHECKING

from ._engine import fresh, record
from ._isolated import IsolatedPoint
from .molecule import Molecule
from .units import g_per_mol, kJ_per_mol, nm

if TYPE_CHECKING:
    from ._optimization import Optimization
    from .bio._pubchem import PubChemPreparation
    from .cp2k import CP2K
    from .dftbplus import DFTBPlus
    from .engine_choice import EngineOption
    from .espresso import QuantumEspresso
    from .mopac import MOPAC
    from .nwchem import NWChem
    from .orca import ORCA
    from .psi4_backend import Psi4
    from .pyscf_backend import PySCF
    from .tblite_backend import TBLite
    from .xtb import XTB

# CODATA 2022 and the exact SI Avogadro constant. Providers receive bohr.
BOHR_NM = 0.0529177210544
HARTREE_KJ_MOL = 4.3597447222060e-18 * 6.02214076e23 / 1000
_CHARGES = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9}
Vector = tuple[float, float, float]


@dataclass(frozen=True)
class ElectronicOutput:
    """One converged energy or heat of formation in hartree and ordered derivatives in hartree/bohr."""

    version: str
    energy: float
    gradient: tuple[Vector, ...]
    dipole_au: Vector | None = None

    def __post_init__(self) -> None:
        if self.dipole_au is not None and (
            len(self.dipole_au) != 3 or any(not math.isfinite(x) for x in self.dipole_au)
        ):
            raise ValueError("Expected three finite total dipole components in e bohr.")


@dataclass(frozen=True)
class QuantumStudy:
    """Closed-shell molecular calculation with explicit charge, spin and environment."""

    molecule: Molecule
    method: str
    basis: str | None
    charge: int
    multiplicity: int
    source: str = "User Cartesian geometry"
    pubchem: PubChemPreparation | None = None
    solvent: str | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.molecule, Molecule):
            raise ValueError("Provide a single molecule.")
        if not isinstance(self.method, str) or self.method.upper() not in (
            "RHF",
            "PBE0",
            "PBE",
            "GFN2-XTB",
            "GFN1-XTB",
            "SCC-DFTB",
            "PM7",
        ):
            raise ValueError(
                "Choose RHF, PBE0, PBE, PM7, SCC-DFTB, GFN1-xTB or GFN2-xTB for a closed-shell calculation."
            )
        if self.method.upper() == "PBE":
            if not isinstance(self.basis, str) or self.basis.upper() not in (
                "DZVP-MOLOPT-GTH",
                "PW-PAW-50RY",
            ):
                raise ValueError(
                    "Choose the PBE basis DZVP-MOLOPT-GTH for CP2K or PW-PAW-50RY for QuantumEspresso."
                )
            if self.charge != 0:
                raise ValueError("The isolated PBE profile requires a neutral molecule.")
            object.__setattr__(self, "method", "PBE")
            object.__setattr__(self, "basis", self.basis.upper())
        elif self.method.upper() in ("GFN2-XTB", "GFN1-XTB", "PM7", "SCC-DFTB"):
            name = self.method.upper().replace("-XTB", "-xTB")
            if name in ("PM7", "SCC-DFTB") and self.charge != 0:
                raise ValueError(f"The {name} profile requires a neutral molecule.")
            if self.basis is not None:
                raise ValueError(f"{name} has its own basis. Omit the basis argument.")
            object.__setattr__(self, "method", name)
        else:
            if not isinstance(self.basis, str) or self.basis.upper() not in (
                "STO-3G",
                "6-31G",
            ):
                raise ValueError("Choose STO-3G or 6-31G. No basis substitution.")
            object.__setattr__(self, "method", self.method.upper())
            object.__setattr__(self, "basis", self.basis.upper())
        if type(self.charge) is not int:
            raise ValueError("Use an integer charge number in units of e.")
        if self.solvent is not None:
            from .xtb import ALPB_SOLVENTS

            if self.method != "GFN2-xTB" or self.charge != 0:
                raise ValueError("Implicit ALPB solvent requires a neutral GFN2-xTB study.")
            if (
                not isinstance(self.solvent, str)
                or self.solvent.lower() not in ALPB_SOLVENTS
            ):
                raise ValueError(
                    "Choose an ALPB solvent from " + ", ".join(ALPB_SOLVENTS) + "."
                )
            object.__setattr__(self, "solvent", self.solvent.lower())
        if type(self.multiplicity) is not int or self.multiplicity != 1:
            raise ValueError("Only multiplicity=1 (closed-shell singlet) is supported.")
        atoms = self.molecule.atoms
        if any(a.symbol not in _CHARGES for a in atoms):
            raise ValueError("This molecular profile supports H, C, N, O and F only.")
        if (self.method == "SCC-DFTB" or self.basis == "PW-PAW-50RY") and any(
            a.symbol == "F" for a in atoms
        ):
            raise ValueError("This external parameter set only supports H, C, N and O.")
        if any(a.charge is not None for a in atoms):
            raise ValueError(
                "Provide geometry without per-site charges. Set the total charge number."
            )
        if self.pubchem is not None and self.charge != self.pubchem.charge_number:
            raise ValueError("Changed PubChem charge.")
        if self.electrons < 2 or self.electrons % 2:
            raise ValueError("A closed-shell singlet needs a positive even electron count.")
        # Semiempirical profiles use valence electron counts.
        if self.basis is None and self.active_electrons < 2:
            raise ValueError(
                f"{self.method} requires a positive even valence electron count."
            )
        # Number of spatial orbitals for the supported H and second-row bases.
        hydrogen, heavy = (1, 5) if self.basis == "STO-3G" else (2, 9)
        if self.basis is None:
            hydrogen, heavy = (2 if self.method == "GFN1-xTB" else 1), 4
        elif self.method == "PBE":
            hydrogen, heavy = 5, 13
        capacity = sum(hydrogen if a.symbol == "H" else heavy for a in atoms)
        if self.active_electrons > 2 * capacity:
            raise ValueError("Too many electrons for this basis.")
        points = [a.coordinates_nm() for a in atoms]
        if any(math.dist(a, b) < 0.01 for a, b in combinations(points, 2)):
            raise ValueError("Nuclei closer than 0.01 nm. Check coordinates and units.")

    def in_solvent(self, name: str) -> QuantumStudy:
        """Return a new study in an ALPB continuum. The nuclei are unchanged."""
        if not isinstance(name, str):
            raise ValueError("Provide a named ALPB solvent.")
        return replace(self, solvent=name)

    @property
    def electrons(self) -> int:
        """Return the number of electrons after applying the total charge."""
        return sum(_CHARGES[a.symbol] for a in self.molecule.atoms) - self.charge

    @property
    def active_electrons(self) -> int:
        """Count valence electrons for xTB, PM7 and GTH or all electrons for RHF and PBE0."""
        if self.basis is None or self.method == "PBE":
            return self.electrons - 2 * sum(a.symbol != "H" for a in self.molecule.atoms)
        return self.electrons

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
        params: dict[str, object] = dict(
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

        if any(a.mass is not None for a in self.molecule.atoms):
            params["explicit_masses_g_per_mol"] = [
                a.mass.to(g_per_mol).value if a.mass is not None else None
                for a in self.molecule.atoms
            ]
        if self.method == "PM7":
            params.update(
                active_electrons=self.active_electrons,
                scope="isolated PM7 heat of formation and Cartesian gradient at fixed nuclei",
            )
        if self.method in ("GFN1-xTB", "GFN2-xTB"):
            params.update(
                active_electrons=self.active_electrons,
                electronic_temperature_K=300,
                scope=f"isolated semiempirical {self.method} total energy and gradient at fixed nuclei",
            )
        if self.solvent:
            from .xtb import ALPB_GRID

            params.update(
                solvent=self.solvent,
                solvent_model="ALPB",
                solvent_reference="gsolv [1 M gas/solution]",
                solvent_temperature_K=298.15,
                solvent_grid_per_atom=ALPB_GRID,
                scope="GFN2-xTB total energy and gradient with implicit solvent at fixed nuclei",
            )
        if self.method == "SCC-DFTB":
            from .dftbplus import assets

            params.update(
                active_electrons=self.active_electrons,
                parameter_set="mio-1-1",
                skf_sha256=assets(self),
                electronic_temperature_K=0,
                scc_tolerance=1e-10,
                scope="isolated SCC-DFTB, no dispersion, fixed nuclei",
            )
        if self.method == "PBE":
            from .cp2k import profile as gpw
            from .espresso import profile as pw

            params.update(pw(self) if self.basis == "PW-PAW-50RY" else gpw(self))
        if self.pubchem is not None:
            params["pubchem"] = asdict(self.pubchem)
        return params

    @property
    def fingerprint(self) -> str:
        """Hash the common scientific request before provider translation."""
        raw = json.dumps(
            self.parameters, sort_keys=True, allow_nan=False, separators=(",", ":")
        )
        return hashlib.sha256(raw.encode("utf-8")).hexdigest()

    def translate(
        self,
        *,
        backend: PySCF
        | NWChem
        | XTB
        | CP2K
        | TBLite
        | MOPAC
        | ORCA
        | Psi4
        | DFTBPlus
        | QuantumEspresso,
    ) -> str:
        """Show the exact local input without installing or launching a provider."""
        from .cp2k import CP2K
        from .dftbplus import DFTBPlus
        from .espresso import QuantumEspresso
        from .mopac import MOPAC
        from .nwchem import NWChem
        from .orca import ORCA
        from .psi4_backend import Psi4
        from .pyscf_backend import PySCF
        from .tblite_backend import TBLite
        from .xtb import XTB

        if self.solvent and type(backend) is not XTB:
            raise ValueError("Implicit ALPB solvent requires the native XTB backend.")
        if self.pubchem is not None:
            self.pubchem.check_geometry(self.molecule)
        if self.method == "SCC-DFTB":
            if type(backend) is not DFTBPlus:
                raise ValueError("SCC-DFTB requires DFTBPlus.")
        elif self.method == "PM7":
            if type(backend) is not MOPAC:
                raise ValueError("PM7 requires MOPAC.")
        elif self.method == "GFN1-xTB":
            if type(backend) is not TBLite:
                raise ValueError("GFN1-xTB requires TBLite.")
        elif self.method == "GFN2-xTB":
            if type(backend) not in (XTB, TBLite):
                raise ValueError("GFN2-xTB requires XTB or TBLite.")
        elif self.method == "PBE":
            if self.basis == "PW-PAW-50RY":
                if type(backend) is not QuantumEspresso:
                    raise ValueError("PBE with PAW requires QuantumEspresso.")
            elif type(backend) is not CP2K:
                raise ValueError("PBE with GTH pseudopotentials requires the CP2K backend.")
        elif type(backend) not in (PySCF, NWChem, ORCA, Psi4):
            raise ValueError("Choose PySCF or NWChem for a quantum single point.")
        return backend.translate(self)

    def engines_for(self, task: str) -> tuple[EngineOption, ...]:
        """Check candidate engines without changing this method, basis, charge or spin."""
        from .engine_choice import options

        return options(self.molecule, task, self)

    def optimize(
        self, *, backend: XTB | PySCF | Psi4 | TBLite | DFTBPlus, max_steps: int = 200
    ) -> Optimization:
        """Relax nuclei, then verify the energy and gradient with the same model."""
        from ._optimization import optimize
        from .xtb import XTB

        if isinstance(backend, XTB):
            return optimize(self, backend, max_steps)
        from ._relaxation import relax

        return relax(self, backend, max_steps)

    def run(
        self,
        *,
        backend: PySCF
        | NWChem
        | XTB
        | CP2K
        | TBLite
        | MOPAC
        | ORCA
        | Psi4
        | DFTBPlus
        | QuantumEspresso,
    ) -> IsolatedPoint:
        """Evaluate one fixed geometry, preserving native output and mapped forces."""
        deck = self.translate(backend=backend)
        from .dftbplus import DFTBPlus
        from .espresso import QuantumEspresso

        backend.require()
        if isinstance(backend, (DFTBPlus, QuantumEspresso)):
            backend.check_data(self)
        out = fresh(backend.directory, "quantum")
        (out / backend.input_name).write_text(deck, encoding="utf-8")
        raw = backend.evaluate(self, out)
        if len(raw.gradient) != len(self.centers) or any(
            len(row) != 3 for row in raw.gradient
        ):
            raise ValueError("Incomplete gradient. Expected one Cartesian vector per atom.")
        kind = "heat_of_formation" if self.method == "PM7" else "total_energy"
        if self.solvent:
            kind = "alpb_total_energy"
        energy = (raw.energy * HARTREE_KJ_MOL) * kJ_per_mol
        scale = -(HARTREE_KJ_MOL / BOHR_NM) * (kJ_per_mol / nm)
        forces = tuple((x * scale, y * scale, z * scale) for x, y, z in raw.gradient)
        ids = tuple(range(1, len(forces) + 1))
        (out / "electronic.json").write_text(
            json.dumps(
                dict(
                    **{kind + "_hartree": raw.energy},
                    gradient_hartree_per_bohr=raw.gradient,
                    centers_bohr=self.centers,
                    dipole_e_bohr=raw.dipole_au,
                ),
                allow_nan=False,
                indent=2,
            )
            + "\n"
        )
        result = IsolatedPoint(out, ids, energy, forces, kind)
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
                energy_kind=kind,
                energy_kJ_mol=energy.value,
                forces_kJ_mol_nm=[[v.value for v in row] for row in forces],
                force_convention=f"negative {kind.replace('_', ' ')} gradient in input atom order",
            ),
            (),
        )
        return result
