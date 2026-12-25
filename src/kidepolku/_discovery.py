"""Discover local providers without starting executables or importing optional packages."""

import shutil
import subprocess
import sys
from dataclasses import dataclass
from importlib.metadata import PackageNotFoundError, version
from importlib.util import find_spec


@dataclass(frozen=True)
class EngineInfo:
    """A local presence check with named tasks and installation guidance."""

    name: str
    detected: bool
    tasks: tuple[str, ...]
    requirement: str


def engines() -> tuple[EngineInfo, ...]:
    """List local engine routes. Detection alone cannot certify compatibility."""
    from .orca import ORCA

    try:
        ORCA().require()
    except FileNotFoundError:
        orca = False
    else:
        orca = True
    classical = ("dynamics", "single_point")
    electronic = ("quantum",)
    harmonic = ("quantum", "optimize", "frequencies", "infrared")
    return (
        EngineInfo("LAMMPS", shutil.which("lmp") is not None, classical, "lmp on PATH"),
        EngineInfo(
            "OpenMM", find_spec("openmm") is not None, classical, "kidepolku[openmm]"
        ),
        EngineInfo("GROMACS", shutil.which("gmx") is not None, classical, "gmx on PATH"),
        EngineInfo(
            "XTB", shutil.which("xtb") is not None, ("quantum", "optimize"), "xtb on PATH"
        ),
        EngineInfo("PySCF", find_spec("pyscf") is not None, harmonic, "kidepolku[pyscf]"),
        EngineInfo(
            "NWChem",
            shutil.which("nwchem") is not None,
            electronic,
            "nwchem on PATH and its basis library",
        ),
        EngineInfo(
            "CP2K",
            shutil.which("cp2k") is not None,
            electronic,
            "cp2k on PATH and CP2K_DATA_DIR for isolated PBE",
        ),
        EngineInfo(
            "TBLite", find_spec("tblite") is not None, harmonic, "kidepolku[tblite]"
        ),
        EngineInfo(
            "MOPAC", shutil.which("mopac") is not None, electronic, "OpenMOPAC on PATH"
        ),
        EngineInfo(
            "ORCA",
            orca,
            electronic,
            "KIDEPOLKU_ORCA pointing to licensed ORCA 6 (experimental)",
        ),
        EngineInfo(
            "Psi4", shutil.which("psi4") is not None, harmonic, "psi4 on PATH for RHF"
        ),
        EngineInfo(
            "DFTBPlus",
            shutil.which("dftb+") is not None,
            harmonic,
            "dftb+ on PATH and KIDEPOLKU_DFTB_SK for mio-1-1",
        ),
        EngineInfo(
            "QuantumEspresso",
            shutil.which("pw.x") is not None,
            electronic,
            "pw.x on PATH and KIDEPOLKU_QE_PSEUDO for PBE/PAW",
        ),
    )


_PROBES = {
    "LAMMPS": ("lmp", "-h"),
    "GROMACS": ("gmx", "--version"),
    "XTB": ("xtb", "--version"),
    "Psi4": ("psi4", "--version"),
    "OpenMM": (sys.executable, "-c", "import openmm"),
    "PySCF": (sys.executable, "-c", "import pyscf"),
    "TBLite": (sys.executable, "-c", "import tblite.interface"),
}


def probe() -> str:
    """Start each detected engine once, without a calculation, and report failures."""
    lines = ["Each detected engine was started once. No calculation was run."]
    for info in engines():
        if not info.detected:
            state, detail = "MISSING", info.requirement
        elif info.name not in _PROBES:
            state, detail = "UNTESTED", "found, but has no safe start check"
        else:
            try:
                done = subprocess.run(
                    _PROBES[info.name],
                    capture_output=True,
                    text=True,
                    errors="replace",
                    timeout=60,
                    check=False,
                )
            except (OSError, subprocess.TimeoutExpired) as exc:
                state, detail = "BROKEN", str(exc)
            else:
                state = "BROKEN" if done.returncode else "STARTS"
                errors = done.stderr.strip().splitlines()
                detail = errors[-1] if done.returncode and errors else ""
        lines.append(f"{info.name:<16} {state:<9} {detail}".rstrip())
    return "\n".join(lines)


def inventory() -> str:
    """Show engine presence and optional profile packages, without probing credentials."""
    lines = ["Local engine discovery only. No calculation or compatibility test was run."]
    for info in engines():
        state = "FOUND" if info.detected else "MISSING"
        lines.append(
            f"{info.name:<10} {state:<8} {', '.join(info.tasks):<25} {info.requirement}"
        )
    lines.append("Optional packages")
    for package in (
        "rdkit",
        "openff-toolkit",
        "openff-interchange",
        "openff-forcefields",
        "MDAnalysis",
    ):
        try:
            installed = version(package)
        except PackageNotFoundError:
            installed = "MISSING"
        lines.append(f"{package:<21} {installed}")
    lines.append(
        "Named classical single points require kidepolku[openff] on all three engines."
    )
    lines.append("Water boxes use kidepolku[openff] including OpenMM for preparation.")
    lines.append("GROMACS solution dynamics also requires gmx and kidepolku[mdanalysis].")
    amber = all(shutil.which(exe) for exe in ("antechamber", "sqm"))
    lines.append(
        f"AmberTools {'FOUND' if amber else 'MISSING'}  AM1-BCC requires antechamber and sqm on PATH."
    )
    lines.append("GROMACS single-point forces also require kidepolku[mdanalysis].")
    lines.append("GFN2-xTB uses XTB. RHF and PBE0 use PySCF or NWChem. PBE/GTH uses CP2K.")
    lines.append("PubChem and seeded alcohol geometries require kidepolku[rdkit].")
    lines.append(
        "TBLite supports GFN1/2-xTB. MOPAC reports PM7 heat of formation. ORCA 6 RHF is experimental."
    )
    lines.append(
        "Shared BFGS and harmonic modes require kidepolku[vibrations]. Native XTB optimization is separate."
    )
    return "\n".join(lines)
