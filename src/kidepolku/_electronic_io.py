"""Local execution and strict output checks for molecular gradient files."""

import hashlib
import json
import math
import os
import shutil
import subprocess
from pathlib import Path

from .quantum import QuantumStudy, Vector


def executable(name: str) -> str:
    path = shutil.which(name)
    if path is None:
        raise FileNotFoundError(f"Install {name} and place the executable on PATH.")
    return str(Path(path).absolute())


def library(data_dir: Path | str | None, variable: str) -> Path:
    folder = data_dir or os.environ.get(variable)
    if not folder or not Path(folder).is_dir():
        raise FileNotFoundError(
            f"Set {variable} to the folder containing the required parameter files."
        )
    return Path(folder)


def parameters(folder: Path, expected: dict[str, str], out: Path | None = None) -> None:
    """Check only the required assets. Stage the exact bytes that passed validation."""
    for name, digest in expected.items():
        path = folder / name
        if not path.is_file():
            raise FileNotFoundError(
                f"Missing parameter file {name}. Check the data folder."
            )
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError(
                f"SHA-256 mismatch for {name}. Use the documented parameter set."
            )
        if out is not None:
            with (out / name).open("xb") as stream:
                stream.write(raw)


def invoke(binary: str, deck: str | tuple[str, ...], out: Path) -> str:
    """Launch a fixed input filename in a new directory without a shell."""
    args = (deck,) if isinstance(deck, str) else deck
    with Path(binary).open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    (out / "command.json").write_text(
        json.dumps(dict(arguments=[Path(binary).name, *args], executable_sha256=digest))
    )
    log = out / "process.log"
    with log.open("xb") as stream:
        status = subprocess.run(
            [binary, *args],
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
