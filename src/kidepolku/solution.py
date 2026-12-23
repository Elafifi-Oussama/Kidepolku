"""One confirmed neutral molecule in a periodic, fixed-volume water box."""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import asdict, dataclass, field
from itertools import combinations
from pathlib import Path
from typing import TYPE_CHECKING

from ._engine import _read_trajectory
from ._minimum import MinimumReport
from .bio._assignment import FIELD, SHA256
from .bio._pubchem import PubChemPreparation, _graph, prepare
from .bio.ligand import Ligand
from .diagnostics import Diagnostics, diagnose
from .gromacs import GROMACS
from .molecule import Molecule, magnitude
from .openmm_backend import OpenMM
from .simulation import _steps_for
from .units import K, Quantity, fs, g_per_cm3, mol_per_liter, nm, ps

if TYPE_CHECKING:
    from ._optimization import Optimization
    from .trajectory import Trajectory

# Exact SI Avogadro constant times 10^-24 litres per cubic nanometre.
_MOLAR_NM3 = 0.602214076


@dataclass(frozen=True)
class SolutionRun:
    """Instantaneous NVT samples including the start, without hidden equilibration."""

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

    @property
    def trajectory(self) -> Path:
        """Return the OpenMM DCD or GROMACS native TRR."""
        return self.directory / (
            "run.trr" if self.engine == "GROMACS" else "trajectory.dcd"
        )

    def read_trajectory(self) -> Trajectory:
        """Verify files and read time stamps, identities and periodic images."""
        if self.engine == "GROMACS":
            raise ValueError(
                "GROMACS TRR lacks absolute image counters. Use the native run.trr with run.tpr."
            )
        return _read_trajectory(self.directory, self.trajectory)

    def diagnose(self, observable: str, *, discard: int = 0) -> Diagnostics:
        """Check stationarity and correlations with an explicit discard in samples."""
        if observable not in ("temperature", "potential_energy", "kinetic_energy"):
            raise ValueError("Choose temperature, potential_energy or kinetic_energy.")
        return diagnose(getattr(self, observable), times=self.times, discard=discard)


@dataclass(frozen=True)
class Solution:
    """One neutral Sage solute with explicit partial charges and rigid TIP3P water."""

    compound: Ligand
    confirm_cid: int
    solvent: str
    concentration: Quantity
    density: Quantity
    charges: str
    seed: int
    geometry: Optimization | None = field(default=None, repr=False)
    molecule: Molecule = field(init=False, repr=False)
    origin: PubChemPreparation = field(init=False, repr=False)

    def __post_init__(self) -> None:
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
        molecule, origin = prepare(self.compound, self.confirm_cid, 0, self.seed)
        graph = _graph(origin)
        if (
            not 2 <= len(molecule.atoms) <= 64
            or not any(a.symbol == "C" for a in molecule.atoms)
            or any(a.GetFormalCharge() for a in graph.GetAtoms())
        ):
            raise ValueError(
                "Use a neutral organic solute with at most 64 sites and no formal charges."
            )
        if self.geometry is not None:
            self._check_optimization(origin)
            molecule = self.geometry.molecule
            origin.check_geometry(molecule)
        diameter = max(
            math.dist(a.coordinates_nm(), b.coordinates_nm())
            for a, b in combinations(molecule.atoms, 2)
        )
        if diameter + 0.9 >= self.side.value:
            raise ValueError(
                "Solute too large for the 0.9 nm cutoff. Lower the concentration."
            )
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
    def side(self) -> Quantity:
        """Return the cubic side for exactly one solute at the specified molarity."""
        return math.cbrt(1 / (_MOLAR_NM3 * self.concentration.to(mol_per_liter).value)) * nm

    @property
    def parameters(self) -> dict[str, object]:
        """Describe model assumptions and the requested cell before engine execution."""
        return dict(
            pubchem=asdict(self.origin),
            geometry="RDKit ETKDGv3" if self.geometry is None else "GFN2-xTB optimised",
            xtb_final_study_sha256=None
            if self.geometry is None
            else self.geometry.final_study.fingerprint,
            solute_atoms=len(self.molecule.atoms),
            solvent=self.solvent,
            solute_count=1,
            water_model="rigid TIP3P",
            target_mol_per_L=self.concentration.to(mol_per_liter).value,
            target_g_per_cm3=self.density.to(g_per_cm3).value,
            side_nm=self.side.value,
            field=FIELD,
            field_sha256=SHA256,
            attribution="Open Force Field Initiative, Sage 2.2.1, CC BY 4.0",
            charge_override=self.charges,
            charge_iterations=12 if self.charges == "Gasteiger" else None,
            charge_provider="RDKit"
            if self.charges == "Gasteiger"
            else "AmberTools Antechamber/SQM",
            limits="Exploratory fixed-volume model. No equilibration, solubility or accuracy claim.",
        )

    def simulate(
        self,
        *,
        temperature: Quantity,
        duration: Quantity,
        backend: OpenMM | GROMACS,
        timestep: Quantity = 1 * fs,
        sample_every: Quantity = 10 * fs,
    ) -> SolutionRun:
        """Relax packing clashes, then record NVT dynamics from step zero."""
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
        if self.geometry is not None:
            self._check_optimization(self.origin)
        from ._solution_openmm import run

        return run(self, backend, kelvin, timestep.to(ps).value, steps, stride)

    run = simulate
