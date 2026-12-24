"""A confirmed molecule in periodic water with optional sodium and chloride."""

from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Sequence
from dataclasses import asdict, dataclass, field
from itertools import combinations
from pathlib import Path
from typing import TYPE_CHECKING, Any

from ._engine import _read_trajectory
from ._minimum import MinimumReport
from ._solution_water import WaterStructure, measure
from .bio._assignment import SAGE_FIELDS
from .bio._pubchem import PubChemPreparation, _graph, prepare
from .bio.ligand import Ligand
from .diagnostics import Diagnostics, diagnose
from .gromacs import GROMACS
from .molecule import Molecule, magnitude
from .openmm_backend import OpenMM
from .simulation import _steps_for
from .units import K, Quantity, bar, fs, g_per_cm3, mol_per_liter, nm, ps

if TYPE_CHECKING:
    from ._optimization import Optimization
    from .trajectory import Trajectory

# Exact SI Avogadro constant times 10^-24 litres per cubic nanometre.
_MOLAR_NM3 = 0.602214076


@dataclass(frozen=True)
class SolutionRun:
    """Samples from step zero. Scalar size, density and molarity describe the initial cell."""

    directory: Path
    water_count: int
    atom_count: int
    side: Quantity
    concentration: Quantity
    density: Quantity
    minimization: MinimumReport
    times: tuple[Quantity, ...]
    temperature: tuple[Quantity, ...]
    potential_energy: tuple[Quantity, ...]
    kinetic_energy: tuple[Quantity, ...]

    engine: str = "OpenMM"
    sodium_count: int = 0
    chloride_count: int = 0
    pressure: tuple[Quantity, ...] = ()
    volume: tuple[Quantity, ...] = ()
    densities: tuple[Quantity, ...] = ()
    concentrations: tuple[Quantity, ...] = ()
    box_lengths: tuple[Quantity, ...] = ()

    @property
    def trajectory(self) -> Path:
        """Return the OpenMM DCD or GROMACS native TRR."""
        return self.directory / (
            "run.trr" if self.engine == "GROMACS" else "trajectory.dcd"
        )

    def water_structure(
        self, *, edges: Sequence[Quantity], max_distance: Quantity, min_angle_degrees: float
    ) -> WaterStructure:
        """Measure the O-O RDF and geometric hydrogen bonds between TIP3P waters."""
        return measure(self, edges, max_distance, min_angle_degrees)

    def read_trajectory(self) -> Trajectory:
        """Verify files and read time stamps, identities and periodic images."""
        if self.engine == "GROMACS":
            raise ValueError(
                "GROMACS TRR lacks absolute image counters. Use the native run.trr with run.tpr."
            )
        return _read_trajectory(self.directory, self.trajectory)

    def diagnose(self, observable: str, *, discard: int = 0) -> Diagnostics:
        """Check stationarity and correlations with an explicit discard in samples."""
        allowed: tuple[str, ...] = ("temperature", "potential_energy", "kinetic_energy")
        if self.pressure:
            allowed += ("pressure", "volume", "densities", "concentrations")
        if observable not in allowed:
            raise ValueError("Choose a recorded observable from " + ", ".join(allowed))
        return diagnose(getattr(self, observable), times=self.times, discard=discard)


class _WaterModel:
    """Shared physical contract for direct PubChem and selected-form solutions."""

    molecule: Molecule
    seed: int
    concentration: Quantity
    density: Quantity
    charges: str
    counterion: str | None
    nacl_pairs: int
    solvent: str
    force_field: str = "2.2.1"
    box_shape: str = "cubic"

    def _validate_composition(self) -> int:
        if self.solvent != "water" or self.charges not in ("Gasteiger", "AM1-BCC"):
            raise ValueError(
                "Use solvent='water' and choose charges='Gasteiger' or 'AM1-BCC'."
            )
        if not 0.05 <= magnitude(self.concentration, mol_per_liter, "Concentration") <= 0.2:
            raise ValueError("The small one-solute profile supports 0.05 to 0.2 mol/L.")
        if not 0.95 <= magnitude(self.density, g_per_cm3, "Solution density") <= 1.05:
            raise ValueError("Choose a target solution density from 0.95 to 1.05 g/cm^3.")
        if type(self.seed) is not int or not 1 <= self.seed <= 2147483645:
            raise ValueError("Choose an integer seed in 1..2147483645.")
        if type(self.nacl_pairs) is not int or not 0 <= self.nacl_pairs <= 5:
            raise ValueError("Choose an integer nacl_pairs count from 0 to 5.")
        if self.counterion not in (None, "Na+", "Cl-"):
            raise ValueError("Choose counterion='Na+' or 'Cl-' for a monovalent solute.")
        # An explicit counterion is also the researcher's charge confirmation.
        charge = int(self.counterion == "Cl-") - int(self.counterion == "Na+")
        if charge and self.charges != "Gasteiger":
            raise ValueError("AM1-BCC currently requires a neutral solute. No fallback.")
        return charge

    def _check_size(self, molecule: Molecule) -> None:
        diameter = max(
            math.dist(a.coordinates_nm(), b.coordinates_nm())
            for a, b in combinations(molecule.atoms, 2)
        )
        if diameter + 0.9 >= min(x.value for x in self.box_lengths):
            raise ValueError(
                "Solute too large for the 0.9 nm cutoff. Lower the concentration."
            )

    @property
    def box_lengths(self) -> tuple[Quantity, Quantity, Quantity]:
        """Return initial x, y and z lengths at fixed solute molarity."""
        if self.box_shape == "cubic":
            return self.side, self.side, self.side
        if self.box_shape != "orthorhombic":
            raise ValueError("Choose cubic or orthorhombic.")
        short = self.side.value / math.cbrt(1.2)
        return short * nm, short * nm, (1.2 * short) * nm

    @property
    def parameters(self) -> dict[str, object]:
        """Return the reviewed solute and solution protocol."""
        raise NotImplementedError

    def _solute_graph(self) -> Any:
        raise NotImplementedError

    def _verify_start(self) -> None:
        pass

    def _model_parameters(self) -> dict[str, object]:
        filename, digest = SAGE_FIELDS[self.force_field]
        return dict(
            solute_atoms=len(self.molecule.atoms),
            solvent=self.solvent,
            solute_count=1,
            sodium_count=self.sodium_count,
            chloride_count=self.chloride_count,
            counterion=self.counterion,
            nacl_pairs=self.nacl_pairs,
            initial_added_NaCl_mol_per_L=self.nacl_pairs
            * self.concentration.to(mol_per_liter).value,
            water_model="rigid TIP3P",
            target_mol_per_L=self.concentration.to(mol_per_liter).value,
            target_g_per_cm3=self.density.to(g_per_cm3).value,
            side_nm=self.side.value,
            field=filename,
            field_sha256=digest,
            attribution=f"Open Force Field Initiative, Sage {self.force_field}, CC BY 4.0",
            box_shape=self.box_shape,
            box_lengths_nm=[x.value for x in self.box_lengths],
            charge_override=self.charges,
            charge_iterations=12 if self.charges == "Gasteiger" else None,
            charge_provider="RDKit"
            if self.charges == "Gasteiger"
            else "AmberTools Antechamber/SQM",
            limits="Exploratory single-solute model. No equilibration, solubility or accuracy claim.",
        )

    @property
    def sodium_count(self) -> int:
        """Number of sodium ions including any explicitly requested counterion."""
        return self.nacl_pairs + int(self.counterion == "Na+")

    @property
    def chloride_count(self) -> int:
        """Number of chloride ions including any explicitly requested counterion."""
        return self.nacl_pairs + int(self.counterion == "Cl-")

    @property
    def side(self) -> Quantity:
        """Return the volume-equivalent cubic side. Use box_lengths for the cell axes."""
        return math.cbrt(1 / (_MOLAR_NM3 * self.concentration.to(mol_per_liter).value)) * nm

    def simulate(
        self,
        *,
        temperature: Quantity,
        duration: Quantity,
        backend: OpenMM | GROMACS,
        timestep: Quantity = 1 * fs,
        sample_every: Quantity = 10 * fs,
        pressure: Quantity | None = None,
    ) -> SolutionRun:
        """Run NVT, or request isotropic NPT explicitly with a pressure target."""
        if type(backend) not in (OpenMM, GROMACS):
            raise ValueError(
                "Explicit small-molecule water simulations require OpenMM() or GROMACS()."
            )
        kelvin = magnitude(temperature, K, "Temperature")
        if not 273 <= kelvin <= 330:
            raise ValueError("This water profile supports 273 to 330 K.")
        dt = magnitude(timestep, fs, "Timestep")
        if not 0 < dt <= 1:
            raise ValueError(
                "Use a positive timestep up to 1 fs for flexible solute bonds."
            )
        steps = _steps_for(duration, timestep)
        stride = _steps_for(sample_every, timestep)
        if steps % stride or steps > 2**31 - 1:
            raise ValueError("Use whole sampling intervals and a signed 32-bit step count.")
        target_bar = None
        if pressure is not None:
            target_bar = magnitude(pressure, bar, "Pressure")
            if target_bar <= 0 or steps < 25:
                raise ValueError("NPT requires positive pressure and at least 25 steps.")
        if target_bar is not None and self.box_shape != "cubic":
            raise ValueError("Orthorhombic water boxes currently require NVT.")
        self._verify_start()
        from ._solution_openmm import run

        return run(self, backend, kelvin, timestep.to(ps).value, steps, stride, target_bar)

    run = simulate


@dataclass(frozen=True)
class Solution(_WaterModel):
    """One Sage solute with explicit partial charges and rigid TIP3P water."""

    compound: Ligand
    confirm_cid: int
    solvent: str
    concentration: Quantity
    density: Quantity
    charges: str
    seed: int
    geometry: Optimization | None = field(default=None, repr=False)
    nacl_pairs: int = 0
    counterion: str | None = None
    pre_optimize: str | None = None
    molecule: Molecule = field(init=False, repr=False)
    origin: PubChemPreparation = field(init=False, repr=False)

    def __post_init__(self) -> None:
        charge = self._validate_composition()
        if self.geometry is not None and self.pre_optimize is not None:
            raise ValueError(
                "Choose either an optimized geometry or MMFF94 pre-optimization."
            )
        molecule, origin = prepare(
            self.compound,
            self.confirm_cid,
            charge,
            self.seed,
            pre_optimize=self.pre_optimize,
        )
        graph = _graph(origin)
        if (
            not 2 <= len(molecule.atoms) <= 64
            or not any(a.symbol == "C" for a in molecule.atoms)
            or sum(abs(a.GetFormalCharge()) for a in graph.GetAtoms()) != abs(charge)
        ):
            raise ValueError(
                "Use an organic solute with at most 64 sites and at most one unit charge."
            )
        if self.geometry is not None:
            self._check_optimization(origin)
            molecule = self.geometry.molecule
            origin.check_geometry(molecule)
        self._check_size(molecule)
        object.__setattr__(self, "molecule", molecule)
        object.__setattr__(self, "origin", origin)

    def _check_optimization(self, origin: PubChemPreparation) -> None:
        from ._optimization import Optimization

        opt = self.geometry
        if not isinstance(opt, Optimization):
            raise ValueError("Supply the confirmed PubChem xTB optimisation result.")
        study = opt.final_study
        info = json.loads((opt.directory / "provenance.json").read_bytes())
        if (
            study.pubchem is None
            or study.pubchem.record_sha256 != origin.record_sha256
            or study.pubchem.cid != origin.cid
            or study.method != "GFN2-xTB"
            or info.get("converged") is not True
            or info.get("final_study_sha256") != study.fingerprint
            or hashlib.sha256((opt.directory / "optimized.xyz").read_bytes()).hexdigest()
            != info["sha256"]["optimized.xyz"]
        ):
            raise ValueError("Changed xTB geometry or different PubChem record.")

    @property
    def parameters(self) -> dict[str, object]:
        """Describe model assumptions and the requested cell before engine execution."""
        return dict(
            pubchem=asdict(self.origin),
            geometry="RDKit ETKDGv3 + MMFF94"
            if self.pre_optimize
            else "RDKit ETKDGv3"
            if self.geometry is None
            else "GFN2-xTB optimised",
            xtb_final_study_sha256=None
            if self.geometry is None
            else self.geometry.final_study.fingerprint,
            **self._model_parameters(),
        )

    def _solute_graph(self) -> Any:
        return _graph(self.origin)

    def _verify_start(self) -> None:
        if self.geometry is not None:
            self._check_optimization(self.origin)
