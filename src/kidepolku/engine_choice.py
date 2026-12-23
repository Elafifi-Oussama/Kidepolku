"""Compare bounded molecular tasks against known profiles without starting a job."""

from __future__ import annotations

from dataclasses import dataclass
from importlib.util import find_spec

from ._discovery import engines
from ._relaxation import IR_PROFILES, PROFILES, check_profile
from .cp2k import CP2K
from .dftbplus import DFTBPlus
from .espresso import QuantumEspresso
from .molecule import Molecule
from .mopac import MOPAC
from .nwchem import NWChem
from .orca import ORCA
from .psi4_backend import Psi4
from .pyscf_backend import PySCF
from .quantum import QuantumStudy
from .tblite_backend import TBLite
from .xtb import XTB

MODELS: dict[str, dict[str, tuple[str | None, ...]]] = {
    "Psi4": {"RHF": ("STO-3G", "6-31G")},
    "DFTBPlus": {"SCC-DFTB": (None,)},
    "QuantumEspresso": {"PBE": ("PW-PAW-50RY",)},
    "XTB": {"GFN2-xTB": (None,)},
    "TBLite": {"GFN1-xTB": (None,), "GFN2-xTB": (None,)},
    "MOPAC": {"PM7": (None,)},
    "ORCA": {"RHF": ("STO-3G", "6-31G")},
    "CP2K": {"PBE": ("DZVP-MOLOPT-GTH",)},
    "NWChem": {"RHF": ("STO-3G", "6-31G"), "PBE0": ("STO-3G", "6-31G")},
    "PySCF": {"RHF": ("STO-3G", "6-31G"), "PBE0": ("STO-3G", "6-31G")},
}
BACKENDS = {
    "Psi4": Psi4,
    "QuantumEspresso": QuantumEspresso,
    "DFTBPlus": DFTBPlus,
    "MOPAC": MOPAC,
    "TBLite": TBLite,
    "ORCA": ORCA,
    "XTB": XTB,
    "CP2K": CP2K,
    "PySCF": PySCF,
    "NWChem": NWChem,
}


@dataclass(frozen=True)
class EngineOption:
    """One molecular profile with local preflight and the known workload."""

    engine: str
    method: str
    basis: str | None
    available: bool
    reason: str
    workload: str
    displaced_gradients: int
    experimental: bool


def _work(study: QuantumStudy, task: str, extra: int) -> str:
    """Report operations and basis size instead of guessing elapsed time."""
    if study.method in ("RHF", "PBE0"):
        h, heavy = (1, 5) if study.basis == "STO-3G" else (2, 9)
        count = sum(h if s == "H" else heavy for s, _ in study.centers)
        cost = f"{count} Gaussian basis functions"
    elif study.method == "PBE":
        cost = "Plane-wave grid"
    else:
        cost = "Semiempirical model"
    if task == "point":
        return f"{cost} · one energy and gradient"
    suffix = f" + {extra} displaced gradients" if extra else ""
    return f"{cost} · optimization with endpoint checks{suffix}"


def options(
    molecule: Molecule, task: str, requested: QuantumStudy | None = None
) -> tuple[EngineOption, ...]:
    """Report applicable methods in readiness order. Never run or substitute an engine."""
    if task not in ("point", "optimize", "frequencies", "infrared"):
        raise ValueError("Choose point, optimize, frequencies or infrared.")
    info = {i.name: i for i in engines()}
    extra = 6 * len(molecule.atoms) if task in ("frequencies", "infrared") else 0
    rows = []
    for name, models in MODELS.items():
        native = name == "XTB" and task == "optimize"
        methods = IR_PROFILES if task == "infrared" else PROFILES
        for method, bases in models.items():
            if task != "point" and not native and method not in methods.get(name, ()):
                continue
            for basis in bases:
                if requested and (method, basis) != (requested.method, requested.basis):
                    continue
                try:
                    study = requested or molecule.quantum(
                        method=method, basis=basis, charge=0, multiplicity=1
                    )
                    if task != "point" and not native:
                        check_profile(study, name, infrared=task == "infrared")
                    backend = BACKENDS[name]()
                    study.translate(backend=backend)
                except ValueError as exc:
                    rows.append(
                        EngineOption(
                            name,
                            method,
                            basis,
                            False,
                            str(exc),
                            "Incompatible geometry or model",
                            extra,
                            name == "ORCA",
                        )
                    )
                    continue
                reason = (
                    "" if info[name].detected else f"Requires {info[name].requirement}."
                )
                if (
                    not reason
                    and task != "point"
                    and not native
                    and any(find_spec(p) is None for p in ("numpy", "scipy"))
                ):
                    reason = "Install kidepolku[vibrations]."
                if not reason and isinstance(backend, (CP2K, QuantumEspresso, DFTBPlus)):
                    try:
                        backend.require()
                        if isinstance(backend, (QuantumEspresso, DFTBPlus)):
                            backend.check_data(study)
                    except (ValueError, OSError) as exc:
                        reason = str(exc)
                rows.append(
                    EngineOption(
                        name,
                        method,
                        basis,
                        not reason,
                        reason,
                        _work(study, task, extra),
                        extra,
                        name == "ORCA",
                    )
                )
    return tuple(
        sorted(rows, key=lambda x: (not x.available, x.experimental, x.engine, x.method))
    )
