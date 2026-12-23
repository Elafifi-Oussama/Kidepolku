"""Local execution and strict output checks for molecular gradient files."""

import hashlib
import json
import math
import subprocess
from pathlib import Path

from .quantum import QuantumStudy, Vector


def invoke(binary: str, deck: str, out: Path) -> str:
    """Launch a fixed input filename in a new directory without a shell."""
    with Path(binary).open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    (out / "command.json").write_text(
        json.dumps(dict(arguments=[Path(binary).name, deck], executable_sha256=digest))
    )
    log = out / "process.log"
    with log.open("xb") as stream:
        status = subprocess.run(
            [binary, deck],
            cwd=out,
            stdin=subprocess.DEVNULL,
            stdout=stream,
            stderr=subprocess.STDOUT,
            check=False,
        )
    if status.returncode:
        raise RuntimeError(f"Local engine exited with {status.returncode}. Inspect {log}.")
    return log.read_text(errors="replace")


def number(text: str) -> float:
    """Reject missing and nonfinite fields, including Fortran overflow."""
    value = float(text.replace("D", "E"))
    if not math.isfinite(value):
        raise ValueError("Expected finite electronic output.")
    return value


def check_centers(
    study: QuantumStudy, symbols: list[str], coords_bohr: list[float]
) -> None:
    """Check all coordinates in input order to 1e-7 bohr."""
    expected = [v for _, p in study.centers for v in p]
    if (
        symbols != [s for s, _ in study.centers]
        or len(coords_bohr) != len(expected)
        or any(
            not math.isclose(a, b, abs_tol=1e-7, rel_tol=0)
            for a, b in zip(coords_bohr, expected, strict=True)
        )
    ):
        raise ValueError("Atom order or coordinates changed in the engine output.")


def vectors(values: list[float], count: int) -> tuple[Vector, ...]:
    """Require one complete gradient vector per input atom."""
    if len(values) != 3 * count:
        raise ValueError("Incomplete Cartesian gradient.")
    return tuple(
        (values[i], values[i + 1], values[i + 2]) for i in range(0, len(values), 3)
    )
