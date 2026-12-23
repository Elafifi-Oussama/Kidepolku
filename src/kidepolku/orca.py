"""Experimental single-process ORCA 6 route. No ORCA software is distributed."""

from __future__ import annotations

import os
import re
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar

from ._electronic_io import check_centers, invoke, number, vectors
from .quantum import _CHARGES, ElectronicOutput, QuantumStudy


@dataclass(frozen=True)
class ORCA:
    """Use a researcher-supplied absolute path, never a PATH namesake."""

    executable: str | None = None
    directory: Path | str | None = None
    input_name: ClassVar[str] = "point.inp"

    def require(self) -> str:
        """Require an explicit, executable local installation."""
        path = Path(
            self.executable
            if self.executable is not None
            else os.getenv("KIDEPOLKU_ORCA", "")
        )
        if not path.is_absolute() or not path.is_file() or not os.access(path, os.X_OK):
            raise FileNotFoundError(
                "Set KIDEPOLKU_ORCA to the absolute path of your licensed ORCA 6 executable."
            )
        return str(path)

    def translate(self, study: QuantumStudy) -> str:
        """Keep RHF and the requested basis explicit, in bohr without symmetry."""
        if study.method != "RHF":
            raise ValueError("The experimental ORCA profile requires RHF.")
        rows = [
            f"! RHF {study.basis} TightSCF EnGrad Bohrs",
            f"* xyz {study.charge} 1",
        ]
        rows.extend(f" {s} {x:.15f} {y:.15f} {z:.15f}" for s, (x, y, z) in study.centers)
        return "\n".join([*rows, "*", ""])

    def evaluate(self, study: QuantumStudy, out: Path) -> ElectronicOutput:
        """Require normal completion and verify atom order in the native gradient."""
        log = invoke(self.require(), self.input_name, out)
        return parse(study, log, (out / "point.engrad").read_text())


def parse(study: QuantumStudy, log: str, engrad: str) -> ElectronicOutput:
    """Expect one ORCA 6 SCF and a complete energy, gradient and geometry."""
    version = re.search(r"Program Version\s+(6\.\d+\.\d+)", log)
    energies = re.findall(r"FINAL SINGLE POINT ENERGY\s+(\S+)", log)
    if (
        not version
        or log.count("ORCA TERMINATED NORMALLY") != 1
        or "SCF CONVERGED AFTER" not in log
        or "NOT CONVERGED" in log.upper()
        or len(energies) != 1
    ):
        raise ValueError("Expected one converged, normally terminated ORCA 6 calculation.")
    fields = [
        word for line in engrad.splitlines() for word in line.partition("#")[0].split()
    ]
    count = len(study.centers)
    if len(fields) != 2 + 7 * count or int(fields[0]) != count:
        raise ValueError("Incomplete ORCA gradient or atom count mismatch.")
    energy = number(fields[1])
    if abs(number(energies[0]) - energy) > 1e-7:
        raise ValueError("ORCA energy and gradient file disagree.")
    split = 2 + 3 * count
    labels = {str(n): s for s, n in _CHARGES.items()}
    symbols = [labels.get(value, "") for value in fields[split::4]]
    check_centers(
        study, symbols, [number(v) for i, v in enumerate(fields[split:]) if i % 4]
    )
    return ElectronicOutput(
        version[1], energy, vectors([number(v) for v in fields[2:split]], count)
    )
