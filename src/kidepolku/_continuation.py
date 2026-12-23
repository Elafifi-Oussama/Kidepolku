"""One fixed GROMACS NVE restart control. Never append to the original files."""

from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
from dataclasses import dataclass
from itertools import product
from pathlib import Path
from typing import TYPE_CHECKING

from ._engine import Dynamics, record
from ._portable import State, initial_state
from .ensembles import NVE
from .gromacs import _COMMANDS, GROMACS, _call, _collect, _inputs, _read_xvg
from .units import K, Pa, Quantity, kJ_per_mol

if TYPE_CHECKING:
    from .simulation import Simulation

_PAUSE = (_COMMANDS[0], (*_COMMANDS[1], "-nsteps", "20"))
_RESUME = ((*_COMMANDS[1], "-cpi", "run.cpt", "-append"), _COMMANDS[2])
_COPY = ("run.tpr", "run.cpt", "run.trr", "run.edr", "run.log")
_INPUTS = ("run.mdp", "system.gro", "system.top")


def _hash(path: Path) -> str:
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"Missing or linked restart file {path.name}.")
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def _identity(engine: GROMACS) -> tuple[Path, str, str]:
    found = shutil.which(engine.executable)
    if found is None:
        raise FileNotFoundError("Install GROMACS.")
    binary = Path(found).resolve()
    info = subprocess.run(
        [binary, "--version"], capture_output=True, check=True, text=True
    ).stdout
    version = re.search(r"(?m)^GROMACS version:\s*(\S+)", info)
    if not version or not re.search(r"(?m)^Precision:\s*mixed\s*$", info):
        raise ValueError("This restart requires a mixed-precision GROMACS build.")
    return binary, version[1], _hash(binary)


def _check(binary: Path, version: str, folder: Path, part: int) -> None:
    text = subprocess.run(
        [binary, "dump", "-cp", "run.cpt"],
        cwd=folder,
        text=True,
        check=True,
        capture_output=True,
    ).stdout
    expected = {
        "GROMACS version": version,
        "GROMACS double precision": "0",
        "#atoms": "216",
        "#PP-ranks": "1",
        "simulation part #": str(part),
        "step": str(part * 20),
        "t": f"{part * 0.02:.6f}",
    }
    for key, value in expected.items():
        fields = re.findall(rf"(?m)^{re.escape(key)} = (.*)$", text)
        if fields != [value]:
            raise ValueError(f"Incompatible checkpoint {key}.")


def _frozen(sim: Simulation, steps: int) -> State:
    state = initial_state(sim, steps)
    grid = tuple(product(((i + 0.5) * 2.2 / 6 for i in range(6)), repeat=3))
    if (
        state.positions != grid
        or state.cutoff != 2.5 * 0.3405
        or not isinstance(sim.ensemble, NVE)
        or sim.ensemble.initial_temperature != 85 * K
    ):
        raise ValueError(
            "Simulation identity requires the 6³ grid at 85 K with cutoff 2.5 sigma."
        )
    if (
        steps,
        len(state.positions),
        state.mass,
        state.sigma,
        state.epsilon,
        state.dt,
        state.box,
        sim.seed,
    ) != (40, 216, 39.948, 0.3405, 0.996, 0.001, (2.2,) * 3, 42) or any(
        a.symbol != "Ar" for a in sim.system.atoms()
    ):
        raise ValueError(
            "Use the 216-site argon NVE control with seed 42, 1 fs and 40 steps."
        )
    return state


@dataclass(frozen=True)
class NVECheckpoint:
    """Pin the original pause manifest outside its run directory."""

    directory: Path
    manifest_sha256: str

    def resume(self, simulation: Simulation, *, backend: GROMACS) -> Dynamics:
        """Verify the manifest, same executable, native inputs and step before continuing."""
        path = self.directory / "provenance.json"
        if _hash(path) != self.manifest_sha256:
            raise ValueError("Changed checkpoint manifest.")
        data = json.loads(path.read_text())
        state = _frozen(simulation, 40)
        if json.loads(json.dumps(state.metadata["inputs"])) != data["inputs"]:
            raise ValueError("Simulation identity changed.")
        for name in (*_COPY, *_INPUTS):
            if _hash(self.directory / name) != data["sha256"][name]:
                raise ValueError(f"Changed restart file {name}.")
        binary, version, digest = _identity(backend)
        if version != data["version"] or digest != data["executable_sha256"]:
            raise ValueError("Use the same GROMACS build.")
        out = _inputs(state, backend.directory)
        for name in _COPY:
            shutil.copyfile(self.directory / name, out / name)
        for name in (*_INPUTS, *_COPY):
            if _hash(out / name) != data["sha256"][name]:
                raise ValueError(f"Different restart input {name}.")
        _check(binary, version, out, 1)
        _call(backend, out, _RESUME)
        _check(binary, version, out, 2)
        state.metadata.update(
            continuation_commands=_RESUME,
            parent_sha256=self.manifest_sha256,
            checkpoint_sha256=data["sha256"]["run.cpt"],
            executable_sha256=digest,
            continued_from_step=20,
        )
        return _collect(state, out)

    def check_continuity(self, *, continuous: Dynamics, continued: Dynamics) -> Continuity:
        """Recheck the 41-sample native energy traces against the pinned checkpoint."""
        path = self.directory / "provenance.json"
        if _hash(path) != self.manifest_sha256:
            raise ValueError("Changed checkpoint manifest.")
        parent = json.loads(path.read_text())
        traces = []
        hashes = []
        for run, expected_parent in ((continuous, None), (continued, self.manifest_sha256)):
            folder = run.directory
            data = json.loads((folder / "provenance.json").read_text())
            if (
                data.get("parent_sha256") != expected_parent
                or data.get("version") != parent["version"]
                or data.get("engine") != "GROMACS"
                or data.get("precision") != "mixed"
                or data.get("inputs") != parent["inputs"]
                or data.get("steps") != 40
            ):
                raise ValueError("Wrong continuous or continued run.")
            for name in (*_INPUTS, "run.trr", "thermo.csv", "energy.xvg"):
                digest = _hash(folder / name)
                if data["sha256"][name] != digest or (
                    name in _INPUTS and parent["sha256"][name] != digest
                ):
                    raise ValueError(f"Different trace input or output {name}.")
            hashes.append(data["sha256"]["energy.xvg"])
            traces.append(_read_xvg(folder / "energy.xvg", 40, 0.001, 216))
        maxima = []
        for attr, unit, budget in (
            ("temperature", K, 1e-4),
            ("pressure", Pa, 100.0),
            ("potential_energy", kJ_per_mol, 0.001),
            ("kinetic_energy", kJ_per_mol, 0.001),
            ("total_energy", kJ_per_mol, 0.001),
        ):
            delta = max(
                abs(getattr(x, attr).to(unit).value - getattr(y, attr).to(unit).value)
                for x, y in zip(*traces, strict=True)
            )
            if delta > budget:
                raise ValueError(f"Restart difference exceeds {attr} budget.")
            maxima.append(float(delta) * unit)
        return Continuity(
            self.manifest_sha256,
            (hashes[0], hashes[1]),
            tuple(r.step for r in traces[1]),
            *maxima,
        )


@dataclass(frozen=True)
class Continuity:
    """Maximum absolute differences of the two identified traces."""

    manifest_sha256: str
    energy_sha256: tuple[str, str]
    steps: tuple[int, ...]
    temperature: Quantity
    pressure: Quantity
    potential_energy: Quantity
    kinetic_energy: Quantity
    total_energy: Quantity


def pause(engine: GROMACS, simulation: Simulation, steps: int, after: int) -> NVECheckpoint:
    if type(after) is not int or after != 20:
        raise ValueError("Pause after step 20 only.")
    state = _frozen(simulation, steps)
    binary, version, digest = _identity(engine)
    folder = _inputs(state, engine.directory)
    _call(engine, folder, _PAUSE)
    _check(binary, version, folder, 1)
    for name in _COPY:
        _hash(folder / name)
    state.metadata.update(
        mode="paused",
        engine="GROMACS",
        commands=_PAUSE,
        version=version,
        executable_sha256=digest,
        checkpoint_step=20,
        checkpoint_time_ps=0.02,
    )
    record(folder, state.metadata, ())
    return NVECheckpoint(folder, _hash(folder / "provenance.json"))
