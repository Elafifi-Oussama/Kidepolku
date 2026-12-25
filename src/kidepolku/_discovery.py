"""Discover local providers without starting executables or importing optional packages."""

import math
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass, replace
from importlib.metadata import PackageNotFoundError, version
from importlib.util import find_spec
from pathlib import Path


@dataclass(frozen=True)
class EngineInfo:
    """A local presence check with named tasks and installation guidance."""

    name: str
    detected: bool
    tasks: tuple[str, ...]
    requirement: str


def _fluid_engine(name: str) -> bool:
    """Look where a study looks, including KIDEPOLKU_LMP and KIDEPOLKU_GMX."""
    from ._fluid import find

    try:
        return bool(find(name))
    except FileNotFoundError:
        return False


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
        EngineInfo("LAMMPS", _fluid_engine("LAMMPS"), classical, "lmp on PATH"),
        EngineInfo(
            "OpenMM", find_spec("openmm") is not None, classical, "kidepolku[openmm]"
        ),
        EngineInfo("GROMACS", _fluid_engine("GROMACS"), classical, "gmx on PATH"),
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
    "XTB": ("xtb", "--version"),
    "Psi4": ("psi4", "--version"),
    "PySCF": (sys.executable, "-c", "import pyscf"),
    "TBLite": (sys.executable, "-c", "import tblite.interface"),
}


def _pair(name: str) -> tuple[str, str]:
    """Run two argon atoms for ten steps and compare the energy with its formula."""
    from ._fluid import ENGINES
    from .study import Study

    fluid = Study(
        study="fluid",
        substance="argon",
        density="1.35 g/cm3",
        temperature="85 K",
        time="0.02 ps",
    ).request()
    r = 1.2 * fluid.sigma
    fluid = replace(fluid, positions=((0.5, 1.0, 1.0), (0.5 + r, 1.0, 1.0)))
    near, far = ((fluid.sigma / d) ** 6 for d in (r, fluid.cutoff))
    exact = 4 * fluid.epsilon * (near * (near - 1) - far * (far - 1))
    with tempfile.TemporaryDirectory(prefix="kidepolku-doctor-") as folder:
        try:
            found = ENGINES[name](fluid, Path(folder)).series.potential[0]
        except (OSError, RuntimeError, ValueError) as exc:
            return "BROKEN", str(exc).replace(folder, "its log")
    if not math.isclose(found, exact, abs_tol=2e-5):
        return "WRONG", f"energy {found:.6g} instead of {exact:.6g} kJ/mol"
    return "WORKS", f"energy of two argon atoms {found:.5f} kJ/mol, exact {exact:.5f}"


def probe() -> str:
    """Start each detected engine once and report failures. Fluid engines run two atoms."""
    lines = ["Each detected engine was started once."]
    for info in engines():
        if not info.detected:
            state, detail = "MISSING", info.requirement
        elif info.name in ("LAMMPS", "OpenMM", "GROMACS"):
            state, detail = _pair(info.name)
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
