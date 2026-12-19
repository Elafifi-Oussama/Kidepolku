"""Scientific setup checks in ordinary Python."""

from importlib.metadata import version

from .academic import Citation, Claim, Hypothesis, Question, Result
from .backends import Backend, DryRun, Local, Slurm
from .ensembles import NPT, NVE, NVT, Barostat, Ensemble, Thermostat
from .experiment import Experiment
from .molecule import Atom, Bond, Molecule
from .observables import check_observables
from .provenance import Provenance
from .report import Finding, Report, Severity
from .simulation import Potential, Simulation
from .system import Box, Inspection, Overlap, System
from .units import (
    J,
    K,
    Pa,
    Quantity,
    Unit,
    UnitError,
    angstrom,
    bar,
    e,
    fs,
    g,
    kg,
    kJ,
    m,
    mol,
    nm,
    one,
    ps,
    s,
)

__version__ = version("kidepolku")

__all__ = [
    "__version__",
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
    "nm",
    "one",
    "ps",
    "s",
]
