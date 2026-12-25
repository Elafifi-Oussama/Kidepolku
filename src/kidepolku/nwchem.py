"""Local NWChem single-point input and checked atomic-unit output."""

from __future__ import annotations

import math
import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar

from ._engine import native_error
from .quantum import ElectronicOutput, QuantumStudy, Vector


@dataclass(frozen=True)
class NWChem:
    """One local NWChem process in an empty working directory."""

    executable: str = "nwchem"
    directory: Path | str | None = None
    input_name: ClassVar[str] = "input.nw"

    def require(self) -> str:
        """Resolve the executable before reserving an output directory."""
        binary = shutil.which(self.executable)
        if not binary:
            raise FileNotFoundError(
                "Install NWChem and its basis library or set NWChem(executable=...)."
            )
        return str(Path(binary).absolute())

    @staticmethod
    def _environment(binary: str, basis: str) -> dict[str, str]:
        """Name the basis library beside the executable if none was configured."""
        env = dict(os.environ)
        library = Path(binary).resolve().parents[1] / "share" / "nwchem" / "libraries"
        if "NWCHEM_BASIS_LIBRARY" not in env and (library / basis).is_file():
            env["NWCHEM_BASIS_LIBRARY"] = f"{library}{os.sep}"
        return env

    def translate(self, study: QuantumStudy) -> str:
        """Disable automatic symmetry and recentering to preserve the input frame."""
        if study.method == "PBE":
            raise ValueError("PBE with GTH pseudopotentials requires CP2K.")
        if study.basis is None:
            raise ValueError("This method needs XTB, TBLite or MOPAC.")
        rows = ["start molecule", "geometry units au noautosym nocenter noautoz"]
        rows.extend(f" {el} {x!r} {y!r} {z!r}" for el, (x, y, z) in study.centers)
        rows.extend(
            [
                "end",
                f"charge {study.charge}",
                "basis spherical",
                f" * library {study.basis.lower()}",
                "end",
            ]
        )
        if study.method == "RHF":
            rows.extend(
                [
                    "scf",
                    " singlet",
                    " rhf",
                    " thresh 1e-10",
                    " maxiter 100",
                    "end",
                    "task scf gradient",
                ]
            )
        else:
            rows.extend(
                [
                    "dft",
                    " xc pbe0",
                    " mult 1",
                    " convergence energy 1e-10 density 1e-8 gradient 1e-7",
                    " iterations 100",
                    " grid xfine",
                    "end",
                    "task dft gradient",
                ]
            )
        return "\n".join(rows) + "\n"

    def evaluate(self, study: QuantumStudy, out: Path) -> ElectronicOutput:
        """Capture the full log and accept just one completed energy and gradient."""
        path = out / "nwchem.log"
        binary = self.require()
        env = self._environment(binary, (study.basis or "").lower())
        with path.open("xb") as log:
            completed = subprocess.run(
                [binary, self.input_name],
                env=env,
                cwd=out,
                stdin=subprocess.DEVNULL,
                stdout=log,
                stderr=subprocess.STDOUT,
            )
        if completed.returncode:
            raise RuntimeError(
                f"NWChem exited with status {completed.returncode}. Check the basis library and {path}."
                f"{native_error(path)}"
            )
        return _parse(study, path.read_text(encoding="utf-8", errors="replace"))


def _parse(study: QuantumStudy, text: str) -> ElectronicOutput:
    """Verify spin, basis, convergence, input order and frame before unit conversion."""
    versions = re.findall(r"\(NWChem\)\s+([0-9][\w.+-]*)", text)
    if (
        len(versions) != 1
        or not re.search(r"(?m)^\s*Total times\s+cpu:", text)
        or re.search(
            r"failed to converge|not converged|convergence failure|convergence failed|fatal error|did not converge|not reach convergence",
            text,
            re.I,
        )
    ):
        raise ValueError("Incomplete or unconverged NWChem output. Inspect nwchem.log.")
    rhf = study.method == "RHF"
    if rhf:
        valid = bool(
            re.search(r"Final\s+RHF\s+results", text)
            and re.search(rf"closed shells\s*=\s*{study.electrons // 2}\b", text)
        )
    else:
        valid = bool(
            "PBE0 Method XC Functional" in text
            and re.search(r"Spin multiplicity:\s*1\b", text)
            and re.search(rf"No\. of electrons\s*:\s*{study.electrons}\b", text)
        )
    if (
        study.basis is None
        or not valid
        or not re.search(rf"(?im)^\s*charge\s*[:=]\s*{study.charge}(?:\.0+)?\s*$", text)
        or not re.search(rf"(?im)^\s*\*\s+{re.escape(study.basis)}\s+on all atoms", text)
    ):
        raise ValueError("NWChem method, basis, charge or spin mismatch.")
    energies = re.findall(r"(?m)^\s*Total (SCF|DFT) energy\s*=\s*(\S+)", text)
    sections = list(re.finditer(r"(?m)^[ \t]*(RHF|DFT) ENERGY GRADIENTS[ \t]*$", text))
    if (
        len(energies) != 1
        or energies[0][0] != ("SCF" if rhf else "DFT")
        or len(sections) != 1
        or sections[0][1] != ("RHF" if rhf else "DFT")
    ):
        raise ValueError("Expected one matching NWChem energy and gradient.")
    energy = float(energies[0][1].replace("D", "E"))
    rows = text[sections[0].end() :].lstrip().splitlines()
    if (
        len(rows) < 3
        or rows[0].split() != ["atom", "coordinates", "gradient"]
        or rows[1].split() != ["x", "y", "z"] * 2
    ):
        raise ValueError("Unknown NWChem gradient layout.")
    centers = study.centers
    values: list[Vector] = []
    for row in rows[2:]:
        if not row.strip():
            break
        fields = row.split()
        i = len(values)
        if (
            len(fields) != 8
            or i >= len(centers)
            or fields[:2] != [str(i + 1), centers[i][0]]
        ):
            raise ValueError("Unexpected NWChem atom count, identity or order.")
        x, y, z, gx, gy, gz = (float(v.replace("D", "E")) for v in fields[2:])
        if not all(
            abs(a - b) <= 5.1e-7 for a, b in zip((x, y, z), centers[i][1], strict=True)
        ):
            raise ValueError("Changed NWChem coordinates or orientation.")
        values.append((gx, gy, gz))
    if (
        len(values) != len(centers)
        or not math.isfinite(energy)
        or not all(math.isfinite(x) for v in values for x in v)
    ):
        raise ValueError("Nonfinite or incomplete NWChem result.")
    return ElectronicOutput(versions[0], energy, tuple(values))
