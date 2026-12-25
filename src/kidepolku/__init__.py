"""Scientific setup checks in ordinary Python."""

from importlib.metadata import version

from ._discovery import EngineInfo, engines
from ._optimization import Optimization
from ._rmsd import RMSDSeries
from .academic import Citation, Claim, Hypothesis, Question, Result
from .backends import Backend, DryRun, Local, Slurm
from .bio import CompoundMatch, CompoundSearch, Ligand, ProteinComplex
from .capabilities import Capability, capability
from .complex_md import ComplexDynamics, ComplexRun
from .cp2k import CP2K
from .dftbplus import DFTBPlus
from .diagnostics import Diagnostics, diagnose
from .diffusion import Diffusion, MSDSeries, diffusion
from .docking import Docking
from .engine_choice import EngineOption
from .ensembles import NPT, NVE, NVT, Barostat, Ensemble, Thermostat
from .espresso import QuantumEspresso
from .experiment import Experiment
from .feynman_hibbs import FeynmanHibbsLennardJones
from .gromacs import GROMACS, IsotropicCRescale
from .infrared import InfraredSpectrum
from .interaction_replicas import compare_interactions
from .lammps.parse import Frame, Thermo, parse_dump, parse_thermo
from .lammps.runner import LAMMPS, LAMMPSPlan, LAMMPSRun
from .lammps.stress import PressureTensor, StressSample
from .ligand_preparation import LigandPreparation
from .ligand_stability import compare_ligand_stability
from .lj import LennardJones
from .manifest import ArgonManifest
from .molecule import Atom, Bond, Molecule
from .mopac import MOPAC
from .neon import NeonHellmann2021
from .neon_pressure import NeonLiquid, PressureMeasurement
from .nwchem import NWChem
from .observables import check_observables
from .openmm_backend import TIP3P, Amber14, OpenMM, ProteinRun, ProteinSimulation
from .orca import ORCA
from .pocket_dynamics import compare_pocket_dynamics
from .preparation import PreparedProtein, ProteinPreparation
from .protein_water import ProteinWaterPlan
from .provenance import Provenance
from .psi4_backend import Psi4
from .pyscf_backend import PySCF
from .quantum import QuantumStudy
from .replicas import Replica, ReplicaResult, combine_replicas
from .report import Finding, Report, Severity
from .simulation import Potential, Simulation
from .solution import Solution, SolutionRun
from .study import Study, StudyError, StudyResult, StudyRun
from .substance import SinglePoint, Substance
from .system import Box, Inspection, Overlap, System
from .tblite_backend import TBLite
from .topology import Topology
from .trajectory import Trajectory
from .units import (
    J,
    K,
    MPa,
    Pa,
    Quantity,
    Unit,
    UnitError,
    angstrom,
    bar,
    e,
    fs,
    g,
    g_per_cm3,
    g_per_mol,
    inverse_cm,
    kg,
    kJ,
    kJ_per_mol,
    km_per_mol,
    m,
    mol,
    mol_per_liter,
    nm,
    one,
    ps,
    rad,
    s,
)
from .vibrations import Vibrations
from .water_protocol import PreparedSolution, WaterProtocol
from .xtb import XTB

__version__ = version("kidepolku")

__all__ = [
    "CompoundMatch",
    "CompoundSearch",
    "Ligand",
    "LigandPreparation",
    "Optimization",
    "Vibrations",
    "InfraredSpectrum",
    "km_per_mol",
    "inverse_cm",
    "XTB",
    "engines",
    "EngineInfo",
    "EngineOption",
    "PySCF",
    "NWChem",
    "CP2K",
    "DFTBPlus",
    "QuantumEspresso",
    "Psi4",
    "MOPAC",
    "TBLite",
    "ORCA",
    "QuantumStudy",
    "SinglePoint",
    "Study",
    "StudyError",
    "StudyResult",
    "StudyRun",
    "Substance",
    "Replica",
    "ReplicaResult",
    "combine_replicas",
    "compare_interactions",
    "compare_ligand_stability",
    "compare_pocket_dynamics",
    "Diagnostics",
    "diagnose",
    "GROMACS",
    "IsotropicCRescale",
    "Amber14",
    "TIP3P",
    "ProteinComplex",
    "PreparedProtein",
    "ProteinPreparation",
    "ProteinWaterPlan",
    "ProteinSimulation",
    "ProteinRun",
    "OpenMM",
    "__version__",
    "LAMMPS",
    "LAMMPSRun",
    "LAMMPSPlan",
    "Frame",
    "Topology",
    "Trajectory",
    "Capability",
    "capability",
    "ArgonManifest",
    "diffusion",
    "Diffusion",
    "ComplexDynamics",
    "ComplexRun",
    "Docking",
    "MSDSeries",
    "RMSDSeries",
    "Thermo",
    "parse_dump",
    "parse_thermo",
    "LennardJones",
    "FeynmanHibbsLennardJones",
    "NeonHellmann2021",
    "NeonLiquid",
    "PressureMeasurement",
    "g_per_cm3",
    "g_per_mol",
    "kJ_per_mol",
    "Atom",
    "Bond",
    "Molecule",
    "Box",
    "System",
    "Inspection",
    "Overlap",
    "Simulation",
    "check_observables",
    "Ensemble",
    "NVE",
    "NVT",
    "NPT",
    "Thermostat",
    "Barostat",
    "Potential",
    "Backend",
    "DryRun",
    "Local",
    "Slurm",
    "Provenance",
    "Question",
    "Hypothesis",
    "Experiment",
    "Result",
    "Claim",
    "Citation",
    "Report",
    "Finding",
    "Severity",
    "Quantity",
    "Unit",
    "UnitError",
    "J",
    "K",
    "MPa",
    "PressureTensor",
    "StressSample",
    "Pa",
    "angstrom",
    "bar",
    "e",
    "fs",
    "g",
    "kg",
    "kJ",
    "m",
    "mol",
    "mol_per_liter",
    "WaterProtocol",
    "PreparedSolution",
    "Solution",
    "SolutionRun",
    "nm",
    "one",
    "ps",
    "rad",
    "s",
]
