"""One isolated GPW/PBE calculation with CP2K and explicit GTH potentials."""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar

from .quantum import ElectronicOutput, QuantumStudy, Vector

_VALENCE = {"H": 1, "C": 4, "N": 5, "O": 6, "F": 7}
_LIBRARIES = ("BASIS_MOLOPT", "GTH_POTENTIALS")
_CUTOFF_RY = 400
_RELATIVE_RY = 50


def _side(study: QuantumStudy) -> int:
    # Preserve axes. Move the origin to the centre of a cube with a vacuum margin.
    extent = max(abs(x) for _, point in study.centers for x in point)
    if extent > 10:
        raise ValueError("Centre a smaller molecule within ±10 bohr per axis for CP2K.")
    return max(24, 2 * math.ceil(10 + extent))


def _potentials(study: QuantumStudy) -> dict[str, str]:
    return {el: f"GTH-PBE-q{_VALENCE[el]}" for el, _ in study.centers}


def profile(study: QuantumStudy) -> dict[str, object]:
    """Record the pseudopotential Hamiltonian and nominal numerical settings."""
    return dict(
        scope="isolated neutral PBE/GPW pseudopotential single point at fixed nuclei",
        active_electrons=study.active_electrons,
        potentials=_potentials(study),
        cutoff_Ry=_CUTOFF_RY,
        relative_cutoff_Ry=_RELATIVE_RY,
        cell_side_bohr=_side(study),
        origin_shift_bohr_per_axis=_side(study) / 2,
        poisson="WAVELET, nonperiodic",
    )


@dataclass(frozen=True)
class CP2K:
    """Optional local CP2K, with the 2025.1 ENERGY_FORCE output layout."""

    executable: str = "cp2k"
    directory: Path | str | None = None
    data_dir: Path | str | None = None
    input_name: ClassVar[str] = "input.inp"

    def _library(self) -> Path:
        home = self.data_dir or os.environ.get("CP2K_DATA_DIR")
        if not home or not all((Path(home) / f).is_file() for f in _LIBRARIES):
            raise FileNotFoundError(
                "Set CP2K_DATA_DIR or CP2K(data_dir=...) to the folder containing "
                "BASIS_MOLOPT and GTH_POTENTIALS."
            )
        return Path(home).resolve()

    def require(self) -> str:
        """Check the executable and data before reserving an output directory."""
        binary = shutil.which(self.executable)
        if not binary:
            raise FileNotFoundError("Install CP2K or set CP2K(executable=...).")
        self._library()
        return str(Path(binary).absolute())

    def translate(self, study: QuantumStudy) -> str:
        """Render a fixed PBE model in bohr without launching CP2K."""
        if study.method != "PBE" or study.basis != "DZVP-MOLOPT-GTH":
            raise ValueError("CP2K requires PBE and DZVP-MOLOPT-GTH.")
        side = _side(study)
        coords = []
        for element, point in study.centers:
            xyz = " ".join(repr(x + side / 2) for x in point)
            coords.append(f"   {element} {xyz}")
        kinds: list[str] = []
        for element, potential in _potentials(study).items():
            kinds.extend(
                (
                    f"  &KIND {element}",
                    f"   BASIS_SET {study.basis}",
                    f"   POTENTIAL {potential}",
                    "  &END KIND",
                )
            )
        atoms = "\n".join(coords)
        species = "\n".join(kinds)
        return f"""&GLOBAL
 PROJECT kide
 PREFERRED_FFT_LIBRARY FFTSG
 RUN_TYPE ENERGY_FORCE
 PRINT_LEVEL MEDIUM
&END GLOBAL
&FORCE_EVAL
 METHOD QUICKSTEP
 &DFT
  BASIS_SET_FILE_NAME BASIS_MOLOPT
  POTENTIAL_FILE_NAME GTH_POTENTIALS
  CHARGE 0
  MULTIPLICITY 1
  &MGRID
   CUTOFF [Ry] {_CUTOFF_RY}
   REL_CUTOFF [Ry] {_RELATIVE_RY}
  &END MGRID
  &POISSON
   PERIODIC NONE
   POISSON_SOLVER WAVELET
  &END POISSON
  &SCF
   EPS_SCF 1e-8
   MAX_SCF 100
   &OT
    MINIMIZER DIIS
    PRECONDITIONER FULL_SINGLE_INVERSE
   &END OT
  &END SCF
  &XC
   &XC_FUNCTIONAL PBE
   &END XC_FUNCTIONAL
  &END XC
 &END DFT
 &SUBSYS
  &CELL
   ABC [bohr] {side} {side} {side}
   PERIODIC NONE
  &END CELL
  &COORD
   UNIT bohr
{atoms}
  &END COORD
{species}
 &END SUBSYS
 &PRINT
  &FORCES ON
  &END FORCES
 &END PRINT
&END FORCE_EVAL
"""

    def evaluate(self, study: QuantumStudy, out: Path) -> ElectronicOutput:
        """Preserve native evidence including hashes of the local basis and potentials."""
        home = self._library()
        hashes = {
            key: hashlib.sha256((home / key).read_bytes()).hexdigest() for key in _LIBRARIES
        }
        (out / "libraries.json").write_text(
            json.dumps(hashes, indent=2) + "\n", encoding="utf-8"
        )
        env = dict(os.environ, CP2K_DATA_DIR=str(home))
        env.setdefault("OMP_NUM_THREADS", "1")
        log = out / "cp2k.log"
        with log.open("xb") as stream:
            run = subprocess.run(
                [self.require(), "-i", self.input_name],
                cwd=out,
                env=env,
                stdin=subprocess.DEVNULL,
                stdout=stream,
                stderr=subprocess.STDOUT,
            )
        if run.returncode:
            raise RuntimeError(f"CP2K failed. Inspect {log}.")
        return _parse(study, log.read_text(encoding="utf-8", errors="replace"))


def _parse(study: QuantumStudy, text: str) -> ElectronicOutput:
    """Accept one converged isolated result, checking the atom and force rows."""
    version = re.findall(r"CP2K\| version string:\s+CP2K version (\S+)", text)
    if (
        len(version) != 1
        or text.count("PROGRAM ENDED AT") != 1
        or text.count("SCF run converged in") != 1
        or re.search(r"NOT CONVERGED|convergence failure|ABORT", text, re.I)
    ):
        raise ValueError("Incomplete or unconverged CP2K calculation. Inspect cp2k.log.")
    model = (
        r"DFT\| Spin restricted Kohn-Sham",
        r"DFT\| Multiplicity\s+1\b",
        r"DFT\| Charge\s+0\b",
        r"FUNCTIONAL\| PBE:",
        r"QS\| Method:\s+GPW\b",
        r"POISSON\| Solver\s+WAVELET\b",
        r"POISSON\| Periodicity\s+NONE\b",
        rf"Number of electrons:\s+{study.active_electrons}\b",
        rf"QS\| Density cutoff \[a.u.\]:\s+{_CUTOFF_RY // 2}\.0\b",
        rf"QS\| Relative density cutoff \[a.u.\]:\s+{_RELATIVE_RY // 2}\.0\b",
    )
    potentials = _potentials(study)
    kinds = re.findall(r"\d+\. Atomic kind:\s+(\w+)\s+Number of atoms:", text)
    if (
        any(not re.search(pattern, text) for pattern in model)
        or kinds != list(potentials)
        or re.findall(r"Orbital Basis Set\s+(\S+)", text) != [study.basis] * len(kinds)
        or re.findall(r"GTH Potential information for\s+(\S+)", text)
        != list(potentials.values())
    ):
        raise ValueError("CP2K method, grid, spin, charge, basis or potential mismatch.")
    energies = re.findall(
        r"ENERGY\| Total FORCE_EVAL \( QS \) energy \[hartree\]\s+(\S+)", text
    )
    marker = "MODULE QUICKSTEP: ATOMIC COORDINATES IN ANGSTROM"
    if len(energies) != 1 or text.count(marker) != 1:
        raise ValueError("Expected one CP2K energy in hartree and one geometry.")
    energy = float(energies[0])
    rows = text.split(marker)[1].strip().split("\n\n")[0].splitlines()[1:]
    centers = study.centers
    if not math.isfinite(energy) or len(rows) != len(centers):
        raise ValueError("Invalid CP2K energy or atom count.")
    shift = _side(study) / 2
    for i, (line, (symbol, point)) in enumerate(zip(rows, centers, strict=True)):
        cols = line.split()
        if (
            len(cols) != 9
            or cols[:3] != [str(i + 1), str(kinds.index(symbol) + 1), symbol]
            or float(cols[7]) != _VALENCE[symbol]
            # CP2K 2025.1 reports its internal bohr as 0.52917720859 angstrom.
            or not all(
                abs(float(cols[4 + j]) - (x + shift) * 0.52917720859) <= 1e-6
                for j, x in enumerate(point)
            )
        ):
            raise ValueError("CP2K atom identity, order or geometry mismatch.")
    forces = [
        line.split()[1:] for line in text.splitlines() if line.strip().startswith("FORCES|")
    ]
    if (
        len(forces) != len(centers) + 4
        or forces[0] != ["Atomic", "forces", "[hartree/bohr]"]
        or forces[1] != ["Atom", "x", "y", "z", "|f|"]
        or forces[-2][:1] != ["Sum"]
        or forces[-1][:3] != ["Total", "atomic", "force"]
    ):
        raise ValueError("Expected a complete CP2K force block in hartree/bohr.")
    gradients: list[Vector] = []
    for i, fields in enumerate(forces[2:-2], 1):
        if len(fields) != 5 or fields[0] != str(i):
            raise ValueError("CP2K force row order changed.")
        x, y, z, norm = map(float, fields[1:])
        if not all(math.isfinite(a) for a in (x, y, z, norm)) or not math.isclose(
            math.hypot(x, y, z), norm, rel_tol=1e-7, abs_tol=1e-12
        ):
            raise ValueError("Invalid CP2K force vector.")
        # ElectronicOutput stores gradients, whereas CP2K prints forces.
        gradients.append((-x, -y, -z))
    return ElectronicOutput(version[0], energy, tuple(gradients))
