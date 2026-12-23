"""Portable offline inventory for the three-engine argon NVE comparison."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ._portable import initial_state
from .simulation import Simulation

_REQUIRED = {
    "LAMMPS": {"in.lammps", "system.data", "log.lammps", "screen.txt", "trajectory.dump"},
    "OpenMM": {
        "initial.xml",
        "final.xml",
        "system.xml",
        "integrator.xml",
        "thermo.csv",
        "trajectory.dcd",
    },
    "GROMACS": {
        "system.gro",
        "system.top",
        "run.mdp",
        "mdout.mdp",
        "run.tpr",
        "run.edr",
        "run.trr",
        "run.log",
        "energy.xvg",
        "thermo.csv",
    },
}


def _digest(path: Path) -> str:
    if path.is_symlink() or not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"Missing, linked or empty {path.name}.")
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _canonical(value: object) -> bytes:
    return json.dumps(
        value, sort_keys=True, allow_nan=False, separators=(",", ":")
    ).encode()


def _inventory(folder: Path, name: str, protocol: dict[str, Any]) -> dict[str, object]:
    source = folder / "provenance.json"
    original = _digest(source)
    raw = json.loads(source.read_text())
    if raw["mode"] != "local-execution" or any(
        raw[k] != protocol[k] for k in ("seed", "steps", "inputs")
    ):
        raise ValueError(f"{name} protocol mismatch.")
    if name == "LAMMPS":
        backend = raw["backend"]
        engine = backend["name"]
        version = raw["engine_version"]
        hashes = raw["files_sha256"]
        sampling = (
            backend["thermo_every"],
            backend["dump_every"],
            backend["equilibration_fraction"],
            backend["block_size"],
        )
        estimates = raw["observables"]
    else:
        engine, version, hashes = raw["engine"], raw["version"], raw["sha256"]
        sampling = (
            raw["sample_every"],
            raw["sample_every"],
            raw["discard_fraction"],
            raw["block_size"],
        )
        estimates = raw["results"]
        if raw["initial_velocities_nm_ps"] != protocol["initial_velocities_nm_ps"]:
            raise ValueError("Initial velocities differ.")
    if engine != name or not version or sampling != (1, 1, 0.2, 10) or len(estimates) != 5:
        raise ValueError(f"Unexpected {name} engine, estimates or sampling.")
    if not _REQUIRED[name] <= hashes.keys():
        raise ValueError(f"Incomplete {name} file list.")
    for file, expected in hashes.items():
        if (
            Path(file).name != file
            or "\\" in file
            or file in (".", "..")
            or _digest(folder / file) != expected
        ):
            raise ValueError(f"Changed {name} file {file}.")
    return dict(version=version, files=hashes, provenance_sha256=original)


@dataclass(frozen=True)
class ArgonManifest:
    """A portable pin. Keep the SHA-256 separately from the mutable run files."""

    path: Path
    sha256: str

    @classmethod
    def create(
        cls, simulation: Simulation, path: Path | str, *, directories: Mapping[str, Path]
    ) -> ArgonManifest:
        """Check all three real 100-step comparisons before creating a new inventory."""
        if set(directories) != set(_REQUIRED) or any(
            a.symbol != "Ar" for a in simulation.system.atoms()
        ):
            raise ValueError(
                "Supply the three argon directories LAMMPS, OpenMM and GROMACS."
            )
        state = initial_state(simulation, 100)
        fields = ("seed", "inputs", "steps", "initial_velocities_nm_ps")
        protocol = json.loads(_canonical({k: state.metadata[k] for k in fields}))
        runs = {name: _inventory(directories[name], name, protocol) for name in _REQUIRED}
        raw = _canonical(dict(schema="argon.v1", protocol=protocol, runs=runs)) + b"\n"
        target = Path(path)
        with target.open("xb") as stream:
            stream.write(raw)
        return cls(target, hashlib.sha256(raw).hexdigest())

    def recheck(self, directories: Mapping[str, Path]) -> dict[str, bool]:
        """Rehash locally, reporting invalid records separately, without running engines."""
        raw = self.path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != self.sha256:
            raise ValueError("Changed manifest.")
        data = json.loads(raw)
        if data.get("schema") != "argon.v1" or set(data["runs"]) != set(_REQUIRED):
            raise ValueError("Incomplete or unknown manifest.")
        valid = {}
        for name in _REQUIRED:
            try:
                valid[name] = (
                    _inventory(directories[name], name, data["protocol"])
                    == data["runs"][name]
                )
            except (ValueError, TypeError, KeyError, OSError, AttributeError):
                valid[name] = False
        return valid
