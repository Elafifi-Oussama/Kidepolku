"""Generate files first, then optionally execute one local LAMMPS process."""

from __future__ import annotations

import hashlib
import math
import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

from .._engine import native_error
from ..academic import Result
from ..diagnostics import Diagnostics
from ..neon import NeonHellmann2021
from ..report import Report
from ..simulation import Simulation
from . import stress as stress_io
from .analysis import Sampling, diagnose_thermo, summarize
from .inputs import render_inputs
from .ne3 import verified_root
from .parse import Frame, Thermo, parse_dump, parse_thermo

INPUTS = ("in.lammps", "system.data")
OUTPUTS = ("log.lammps", "trajectory.dump", "screen.txt")
ARGUMENTS = ("-in", "in.lammps", "-log", "log.lammps")


def _hashes(directory: Path, files: tuple[str, ...]) -> dict[str, str]:
    hashes = {}
    for name in files:
        with (directory / name).open("rb") as stream:
            hashes[name] = hashlib.file_digest(stream, "sha256").hexdigest()
    return hashes


@dataclass(frozen=True)
class LAMMPSPlan:
    """A checked input directory. No executable is required for preparation."""

    simulation: Simulation
    steps: int
    backend: LAMMPS
    directory: Path
    report: Report
    hashes: dict[str, str]
    created_at: datetime


@dataclass(frozen=True)
class LAMMPSRun:
    """Completed local execution with the raw observations and five block estimates."""

    plan: LAMMPSPlan
    thermo: tuple[Thermo, ...]
    trajectory: tuple[Frame, ...]
    sampling: Sampling
    temperature: Result
    pressure: Result
    potential_energy: Result
    kinetic_energy: Result
    total_energy: Result
    hashes: dict[str, str]
    engine_version: str
    finished_at: datetime
    stress: tuple[stress_io.StressSample, ...] = ()

    @property
    def results(self) -> tuple[Result, ...]:
        """Return the five estimates in thermo column order."""
        return (
            self.temperature,
            self.pressure,
            self.potential_energy,
            self.kinetic_energy,
            self.total_energy,
        )

    @property
    def directory(self) -> Path:
        """Locate the original inputs, outputs and provenance.json."""
        return self.plan.directory

    def diagnose(self, observable: str, *, discard: int = 0) -> Diagnostics:
        """Review the saved series with an explicit discard in samples."""
        return diagnose_thermo(
            self.thermo, self.plan.simulation.timestep, observable, discard
        )

    def export_provenance(self, path: str | Path) -> Path:
        """Export the recorded execution details and raw file hashes."""
        from ..provenance import Provenance

        return Provenance(self).export(path)


@dataclass(frozen=True)
class LAMMPS:
    """Local backend. Use prepare() for inputs alone or Simulation.run() to execute."""

    executable: str = "lmp"
    directory: Path | str | None = None
    thermo_every: int = 10
    dump_every: int = 500
    velocities: bool = False
    forces: bool = False
    equilibration_fraction: float = 0.2
    block_size: int = 100
    neon_plugin: Path | str | None = None
    monitor_minimum: bool = False
    image_flags: bool = False

    def __post_init__(self) -> None:
        if not 0 <= self.equilibration_fraction < 1:
            raise ValueError("Choose an equilibration fraction in [0, 1).")
        if type(self.block_size) is not int or self.block_size < 2:
            raise ValueError("Use at least two thermo samples per block.")
        if not self.executable:
            raise ValueError(
                "Set executable to the command name or path of a local LAMMPS binary."
            )

    def prepare(self, simulation: Simulation, steps: int) -> LAMMPSPlan:
        """Write deterministic files to a fresh directory without looking for LAMMPS."""
        from ..provenance import Provenance

        files = render_inputs(
            simulation,
            steps,
            thermo_every=self.thermo_every,
            dump_every=self.dump_every,
            velocities=self.velocities,
            forces=self.forces,
            monitor_minimum=self.monitor_minimum,
            image_flags=self.image_flags,
        )
        if self.directory is None:
            directory = Path(tempfile.mkdtemp(prefix="kidepolku-lammps-", dir=Path.cwd()))
        else:
            directory = Path(self.directory).resolve()
            directory.mkdir(parents=True, exist_ok=True)
            if any(directory.iterdir()):
                raise FileExistsError(
                    f"Keep previous data in {directory}. Choose an empty output directory."
                )
        contents = dict(zip(INPUTS, (files.script, files.data), strict=True))
        if files.table is not None:
            contents[files.table_filename] = files.table
        for name, text in contents.items():
            with (directory / name).open("x", encoding="utf-8", newline="\n") as out:
                out.write(text)
        plan = LAMMPSPlan(
            simulation,
            steps,
            self,
            directory,
            simulation.check(),
            _hashes(directory, tuple(contents)),
            datetime.now(UTC),
        )
        Provenance(plan).export(directory / "provenance.json")
        return plan

    def execute(self, simulation: Simulation, steps: int) -> LAMMPSRun:
        """Run one trusted executable locally, retaining inputs even on failure."""
        plan = self.prepare(simulation, steps)
        directory = plan.directory
        executable = shutil.which(self.executable)
        if executable is None:
            raise FileNotFoundError(
                f"LAMMPS executable {self.executable!r} not found. Install LAMMPS or set executable to its path. Dry-run inputs are in {directory}."
            )
        model = simulation.potential
        arguments = list(ARGUMENTS)
        environment = None
        m3 = isinstance(model, NeonHellmann2021) and model.three_body
        if m3:
            root = verified_root(self.neon_plugin)
            arguments.extend(("-var", "ne3_root", str(root)))
            environment = os.environ.copy()
            environment.pop("LAMMPS_PLUGIN_PATH", None)
        with (directory / "screen.txt").open("xb") as screen:
            completed = subprocess.run(
                [str(Path(executable).absolute()), *arguments],
                env=environment,
                cwd=directory,
                stdout=screen,
                stderr=subprocess.STDOUT,
                check=False,
            )
        if completed.returncode:
            if m3:
                raise RuntimeError(
                    f"LAMMPS M3 failed (exit {completed.returncode}). Check Ne3 plugin compatibility, "
                    f"required styles and pair-distance guard in {directory / 'screen.txt'}."
                )
            raise RuntimeError(
                f"LAMMPS exited with code {completed.returncode}. Inspect {directory / 'screen.txt'} and log.lammps."
                f"{native_error(directory / 'screen.txt')}"
            )
        finished = datetime.now(UTC)
        try:
            run = _read_completed(plan, finished)
        except (ValueError, OSError) as exc:
            raise ValueError(f"Cannot verify LAMMPS output in {directory}. {exc}") from exc
        run.export_provenance(directory / "provenance.json")
        return run


def _read_completed(plan: LAMMPSPlan, finished: datetime) -> LAMMPSRun:
    config = plan.backend
    directory = plan.directory
    model = plan.simulation.potential
    rows = parse_thermo(
        directory / "log.lammps",
        three_body=isinstance(model, NeonHellmann2021) and model.three_body,
    )
    frames = parse_dump(directory / "trajectory.dump", units="real")
    expected = list(range(0, plan.steps, config.thermo_every)) + [plan.steps]
    if [r.step for r in rows] != expected:
        raise ValueError("Missing or unexpected thermo steps.")
    if [f.step for f in frames] != list(range(0, plan.steps + 1, config.dump_every)):
        raise ValueError("Missing or unexpected trajectory frames.")
    count = plan.simulation.system.inspect().atoms
    for (lo, hi), expected_nm in zip(
        frames[0].bounds, plan.simulation.system.box.lengths_nm, strict=True
    ):
        if lo.value != 0 or not math.isclose(hi.value, expected_nm, rel_tol=1e-12):
            raise ValueError("Trajectory cell does not match the specified box.")
    for frame in frames:
        if (
            len(frame.positions) != count
            or (frame.velocities is not None) != config.velocities
            or (frame.forces is not None) != config.forces
            or (frame.image_flags is not None) != config.image_flags
        ):
            raise ValueError("Trajectory does not match the requested atoms or fields.")
    with (directory / "log.lammps").open(encoding="utf-8") as log:
        version = log.readline().strip()
    if not version.startswith("LAMMPS ("):
        raise ValueError("Expected the LAMMPS version in the log header.")
    sampling, results = summarize(
        rows,
        thermo_every=config.thermo_every,
        equilibration_fraction=config.equilibration_fraction,
        block_size=config.block_size,
    )
    outputs: tuple[str, ...] = OUTPUTS
    samples: tuple[stress_io.StressSample, ...] = ()
    if plan.simulation.stress_every is not None:
        assert isinstance(model, NeonHellmann2021)
        samples = stress_io.read(
            directory / stress_io.FILENAME,
            three_body=model.three_body,
            every=plan.simulation.stress_every,
            steps=plan.steps,
            timestep=plan.simulation.timestep,
            thermo=rows,
        )
        outputs += (stress_io.FILENAME,)
    if config.monitor_minimum:
        outputs += ("minimum.dat",)
    hashes = {**plan.hashes, **_hashes(directory, outputs)}
    temperature, pressure, potential, kinetic, total = results
    return LAMMPSRun(
        plan,
        rows,
        frames,
        sampling,
        temperature,
        pressure,
        potential,
        kinetic,
        total,
        hashes,
        version,
        finished,
        samples,
    )
