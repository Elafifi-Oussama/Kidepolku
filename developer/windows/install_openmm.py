"""Opt-in OpenMM add-on for the isolated Windows x64 Studio package only."""

from __future__ import annotations

import hashlib
import io
import sys
import tempfile
import urllib.request
from pathlib import Path
from zipfile import ZipFile

WHEEL = "openmm-8.6.1-cp314-cp314-win_amd64.whl"
URL = (
    "https://files.pythonhosted.org/packages/c6/87/"
    "96dc1d1af72e8de758ca7fc26d8f0d0482b580c99399a02160da5626b344/" + WHEEL
)
SIZE = 13_166_129
DIGEST = "291e40e9977e4c02c116d91d6dae586a8668135f3dece50a682c47b129b2cc8c"


def install(runtime: Path) -> None:
    """Verify the exact upstream archive before staging it in this portable app."""
    target = runtime / "optional-openmm"
    if target.exists():
        raise FileExistsError("OpenMM add-on folder already exists. No changes made.")
    wheel = runtime.parent / WHEEL
    if wheel.is_file():
        with wheel.open("rb") as stream:
            content = stream.read(SIZE + 1)
    else:
        print("Downloading OpenMM 8.6.1 from PyPI (13.2 MB)...", flush=True)
        with urllib.request.urlopen(URL, timeout=60) as response:
            content = response.read(SIZE + 1)
    if len(content) != SIZE or hashlib.sha256(content).hexdigest() != DIGEST:
        raise ValueError("OpenMM file size or SHA-256 mismatch. No files installed.")
    with tempfile.TemporaryDirectory(dir=runtime) as work:
        staging = Path(work) / "packages"
        with ZipFile(io.BytesIO(content)) as archive:
            archive.extractall(staging)
        staging.rename(target)
    print(
        "OpenMM installed in this copy of Studio. Reopen Studio, then Engines > OpenMM > Run argon check."
    )


def main() -> int:
    """Restrict the add-on to its intended portable interpreter."""
    runtime = Path(__file__).resolve().parent
    if (
        sys.platform != "win32"
        or sys.version_info[:2] != (3, 14)
        or not (runtime / "python314._pth").is_file()
        or sys.maxsize < 2**32
        or Path(sys.executable).resolve().parent != runtime
    ):
        print("Use Install OpenMM.cmd in the Windows x64 portable archive.")
        return 1
    try:
        install(runtime)
    except (ValueError, OSError) as exc:
        print("Setup stopped.", exc)
        print(
            "For offline setup, put the official wheel beside Install OpenMM.cmd and run it again."
        )
        print(URL)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
