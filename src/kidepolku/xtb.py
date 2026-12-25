"""External GFN2-xTB calculations with ordered nuclei and native convergence checks."""

from __future__ import annotations

import hashlib
import json
import math
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar

from ._engine import native_text
from .quantum import ElectronicOutput, QuantumStudy, Vector

ALPB_SOLVENTS = {
    "water": "Water",
    "methanol": "Methanol",
    "ethanol": "Ethanol",
    "acetone": "Acetone",
    "acetonitrile": "Acetonitrile",
    "dmso": "Dimethyl sulfoxide (DMSO)",
    "thf": "Tetrahydrofuran (THF)",
    "dioxane": "Dioxane",
    "chcl3": "Chloroform",
    "hexane": "Hexane",
    "benzene": "Benzene",
    "toluene": "Toluene",
}
# The default 230-point cavity grid can leave excessive residual torque.
ALPB_GRID = 5810
ALPB_CONTROL = f"$gbsa\n  grid={ALPB_GRID}\n$end\n"


@dataclass(frozen=True)
class XTB:
    """Optional local xTB executable, with a separate folder for every evaluation."""

    executable: str = "xtb"
    directory: Path | str | None = None
    input_name: ClassVar[str] = "coord"

    def require(self) -> str:
        """Find the native executable before creating the run folder."""
        binary = shutil.which(self.executable)
        if not binary:
            raise FileNotFoundError("Install xTB 6.7.1 or set XTB(executable=...).")
        return str(Path(binary).absolute())

    def translate(self, study: QuantumStudy) -> str:
        """Write a nonperiodic Turbomole coord input in bohr."""
        if study.method != "GFN2-xTB":
            raise ValueError("XTB requires method='GFN2-xTB' with no external basis.")
        rows = [
            f"{x!r} {y!r} {z!r} {symbol.lower()}" for symbol, (x, y, z) in study.centers
        ]
        return "\n".join(["$coord", *rows, "$end", ""])

    def command(
        self, study: QuantumStudy, *, max_steps: int | None = None
    ) -> tuple[str, ...]:
        """Preview explicit program arguments for the gradient or tight optimisation."""
        if study.method != "GFN2-xTB":
            raise ValueError("Choose GFN2-xTB for XTB.")
        operation: tuple[str, ...] = ("--grad",)
        if max_steps is not None:
            if type(max_steps) is not int or max_steps <= 0:
                raise ValueError("Provide a positive integer max_steps.")
            operation = ("--opt", "tight", "--cycles", str(max_steps))
        return (
            self.executable,
            "coord",
            "--gfn",
            "2",
            *operation,
            "--chrg",
            str(study.charge),
            "--uhf",
            "0",
            "--norestart",
            "--acc",
            "0.1",
            "--json",
            "--parallel",
            "1",
            "--etemp",
            "300",
            *(
                ("--alpb", study.solvent, "--input", "solvation.inp")
                if study.solvent
                else ()
            ),
        )

    def _invoke(
        self, study: QuantumStudy, out: Path, max_steps: int | None = None
    ) -> tuple[str, str, float]:
        binary = self.require()
        args = self.command(study, max_steps=max_steps)
        if study.solvent:
            (out / "solvation.inp").write_bytes(ALPB_CONTROL.encode("ascii"))
        with Path(binary).open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        (out / "command.json").write_text(
            json.dumps(
                dict(arguments=["xtb", *args[1:]], executable_sha256=digest), indent=2
            )
            + "\n"
        )
        log = out / "xtb.log"
        with log.open("xb") as stream:
            completed = subprocess.run(
                [binary, *args[1:]],
                cwd=out,
                stdin=subprocess.DEVNULL,
                stdout=stream,
                stderr=subprocess.STDOUT,
            )
        if completed.returncode:
            raise RuntimeError(
                f"xTB exited with status {completed.returncode}. Inspect {log}."
            )
        text = log.read_text(encoding="utf-8", errors="replace")
        if max_steps is not None and (
            "GEOMETRY OPTIMIZATION CONVERGED AFTER" not in text
            or "FAILED TO CONVERGE" in text
        ):
            raise RuntimeError(f"xTB optimisation did not converge. Inspect {log}.")
        version, energy = _summary(study, text, native_text(out / "xtbout.json"))
        return text, version, energy

    def evaluate(self, study: QuantumStudy, out: Path) -> ElectronicOutput:
        """Cross-check the converged energy, coordinates and derivative rows."""
        _, version, energy = self._invoke(study, out)
        gradient = _gradient(study, energy, native_text(out / "gradient"))
        _check_torque(study, gradient)
        return ElectronicOutput(version, energy, gradient)


def _check_torque(study: QuantumStudy, gradient: tuple[Vector, ...]) -> None:
    """Check rotational invariance in vacuum or an isotropic continuum."""
    centers = study.centers
    origin = centers[0][1]
    terms = [[], [], []]  # type: list[list[float]]
    for (_, point), g in zip(centers, gradient, strict=True):
        x, y, z = (a - b for a, b in zip(point, origin, strict=True))
        terms[0].append(y * g[2] - z * g[1])
        terms[1].append(z * g[0] - x * g[2])
        terms[2].append(x * g[1] - y * g[0])
    torque = math.hypot(*(math.fsum(t) for t in terms))
    if torque > 1e-4:
        advice = (
            "Inspect the solvent grid and gradient before using forces."
            if study.solvent
            else "Inspect the native files and cross-check with TBLite before using forces."
        )
        raise ValueError(
            f"xTB gradient has excessive net torque ({torque:.4g} hartree). {advice}"
        )


def _check_environment(study: QuantumStudy, text: str) -> None:
    """Check native model output independently of the echoed command line."""
    models = re.findall(r"^\s*\*\s*Solvation model:\s*(\S+)", text, re.M)
    active = re.search(r"GBSA solvation\s+true\b", text)
    if study.solvent is None:
        if models or active:
            raise ValueError("Unexpected solvent in an isolated xTB calculation.")
        return
    names = re.findall(r"^[ \t]*Solvent[ \t]+(\S+)[ \t]*$", text, re.M)
    states = re.findall(r"^[ \t]*Reference state[ \t]+(.+)$", text, re.M)
    grids = re.findall(r"Grid points\s+(\d+) per atom", text)
    if (
        models != ["ALPB"]
        or names != [study.solvent]
        or [s.strip() for s in states] != ["gsolv [1 M gas/solution]"]
        or grids != [str(ALPB_GRID)]
        or not active
        or "internal GFN2-xTB/ALPB" not in text
        or not re.search(r"Temperature\s+2\.9815E\+02 K", text)
        or "[WARNING]" in text
    ):
        raise ValueError(
            "Unconfirmed xTB ALPB solvent, reference state, grid or parameters. Inspect xtb.log."
        )


def _summary(study: QuantumStudy, text: str, raw: str) -> tuple[str, float]:
    if (
        "normal termination of xtb" not in text
        or "convergence criteria satisfied after" not in text
        or re.search(
            r"failed to converge|not converged|abnormal termination|fatal error", text, re.I
        )
    ):
        raise ValueError("Incomplete or unconverged xTB calculation. Inspect xtb.log.")
    _check_environment(study, text)
    # On Windows xTB copies its own path here without escaping the backslashes.
    metadata = json.loads(re.sub(r'(?m)^\s*"program call":.*\n', "", raw))
    versions = re.findall(r"\* xtb version (\d+\.\d+\.\d+)\b", text)
    energies = re.findall(r"\|\s*TOTAL ENERGY\s+(\S+)\s+Eh\s*\|", text)
    if not isinstance(metadata, dict) or len(versions) != 1 or len(energies) != 1:
        raise ValueError("Expected one xTB calculation and total energy.")
    energy = float(energies[0])
    rounded = metadata.get("total energy")
    if (
        metadata.get("method") != "GFN2-xTB"
        or str(metadata.get("xtb version")).split()[:1] != versions
        or metadata.get("number of electrons") != study.active_electrons
        or metadata.get("number of unpaired electrons") != 0
        or not re.search(rf"net charge\s+{study.charge}\s+:", text)
        or not re.search(r"electronic temp\.\s+300\.0+\s+K", text)
        or not isinstance(rounded, (int, float))
        or isinstance(rounded, bool)
        or not math.isfinite(energy)
        or not abs(energy - rounded) <= 5.1e-9
    ):
        raise ValueError(
            "xTB method, version, charge, spin, temperature or energy mismatch."
        )
    return versions[0], energy


def _coordinates(
    study: QuantumStudy, rows: list[str], *, fixed: bool
) -> tuple[Vector, ...]:
    centers = study.centers
    if len(rows) != len(centers):
        raise ValueError("Changed xTB atom count.")
    result = []
    for row, (symbol, expected) in zip(rows, centers, strict=True):
        fields = row.split()
        if len(fields) != 4 or fields[3].lower() != symbol.lower():
            raise ValueError("Changed xTB atom identity or order.")
        x, y, z = map(float, fields[:3])
        xyz = (x, y, z)
        if not all(map(math.isfinite, xyz)) or (fixed and math.dist(expected, xyz) > 1e-9):
            raise ValueError("Changed or nonfinite xTB coordinates.")
        result.append(xyz)
    return tuple(result)


def _gradient(study: QuantumStudy, energy: float, text: str) -> tuple[Vector, ...]:
    rows = text.strip().splitlines()
    n = len(study.molecule.atoms)
    if len(rows) != 2 * n + 3 or rows[0] != "$grad" or rows[-1] != "$end":
        raise ValueError("Incomplete or duplicate xTB gradient.")
    # Releases up to 6.7 number a single point 1. Release 6.8 numbers it 0.
    header = re.search(r"cycle\s*=\s*[01]\s+SCF energy\s*=\s*(\S+)", rows[1])
    if not header or not abs(float(header[1]) - energy) <= 6e-12:
        raise ValueError("Inconsistent xTB gradient energy.")
    _coordinates(study, rows[2 : n + 2], fixed=True)
    values = []
    for row in rows[n + 2 : -1]:
        x, y, z = map(float, row.split())
        if not all(map(math.isfinite, (x, y, z))):
            raise ValueError("Nonfinite xTB gradient.")
        values.append((x, y, z))
    return tuple(values)
