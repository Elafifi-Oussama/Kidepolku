"""Small local run directories, unit-bearing estimates and artifact inventories."""

import hashlib
import json
import math
import re
import statistics
import tempfile
from dataclasses import dataclass, field
from datetime import UTC, datetime
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from .trajectory import Trajectory

from .academic import Result
from .diagnostics import Diagnostics
from .lammps.analysis import diagnose_thermo
from .lammps.parse import Thermo
from .units import Quantity, Unit


def fresh(directory: str | Path | None, engine: str) -> Path:
    """Reserve a new output directory or accept a previously empty one."""
    if directory is None:
        return Path(tempfile.mkdtemp(prefix=f"kidepolku-{engine}-", dir=Path.cwd()))
    path = Path(directory).resolve()
    path.mkdir(parents=True, exist_ok=True)
    if any(path.iterdir()):
        raise FileExistsError(f"Choose an empty directory to preserve files in {path}.")
    return path


def native_text(path: Path) -> str:
    """Read an engine's own text. A Windows path in it may use the local character set."""
    return path.read_text(encoding="utf-8", errors="replace")


def native_error(log: Path) -> str:
    """Quote the engine's own first error line, so a researcher need not open the log."""
    try:
        with log.open("rb") as stream:
            lines = stream.read(4_000_000).decode("utf-8", "replace").splitlines()
    except OSError:
        return ""
    for i, line in enumerate(lines):
        text = line.strip()
        if re.match(r"ERROR \d+ \[", text):
            # grompp puts the message on the lines below the file name.
            text = " ".join(x.strip() for x in lines[i + 1 : i + 4] if x.strip())
        elif text in ("Fatal error:", "Error in user input:"):
            text = " ".join(x.strip() for x in lines[i + 1 : i + 4] if x.strip())
            text = text.partition(" For more information")[0]
        elif not text.startswith(("ERROR", "Error:", "Fatal")):
            continue
        clean = "".join(c for c in text if c.isprintable())
        return f" Engine message: {clean[:300]}"
    # Without a marked error, the last line often names a missing library.
    last = next((x.strip() for x in reversed(lines) if x.strip()), "")
    clean = "".join(c for c in last if c.isprintable())
    return f" Last line: {clean[:300]}" if clean else ""


# Every OpenMM object that Kidepolku saves. A number is a step kind in a CustomIntegrator.
_OPENMM_TYPES = frozenset(
    """State System LangevinMiddleIntegrator NoseHooverIntegrator VerletIntegrator CustomIntegrator
    HarmonicBondForce HarmonicAngleForce PeriodicTorsionForce RBTorsionForce
    CMAPTorsionForce NonbondedForce CustomNonbondedForce CustomBondForce
    CustomAngleForce CustomTorsionForce CustomExternalForce CMMotionRemover
    MonteCarloBarostat 0 1 2 3 4 5 6 7 8 9""".split()
)


def read_openmm(text: str) -> Any:
    """Load OpenMM XML from a run folder that may have come from someone else.

    OpenMM saves a PythonForce as a pickle. Reading one runs the code stored in it, and
    hashes in the same folder cannot reveal that. Only known object types are accepted.
    """
    from xml.etree import ElementTree

    try:
        root = ElementTree.fromstring(text)
    except ElementTree.ParseError as exc:
        raise ValueError(f"This is not a complete OpenMM file. {exc}") from exc
    found = {node.attrib["type"] for node in root.iter() if "type" in node.attrib}
    if unknown := sorted(found - _OPENMM_TYPES):
        raise ValueError(
            f"This file holds {unknown[0][:60]!r}, which Kidepolku does not write. "
            "It can run code on this computer. Do not use this run folder."
        )
    # Pass on only what was checked, so two XML parsers cannot read it differently.
    checked = ElementTree.tostring(root, encoding="unicode")
    return import_module("openmm").XmlSerializer.deserialize(checked)


def record(directory: Path, metadata: dict[str, Any], results: tuple[Result, ...]) -> None:
    """Hash the files from the completed run and include the estimator definitions."""
    hashes = {}
    for item in sorted(directory.iterdir()):
        if item.is_file() and item.name != "provenance.json":
            with item.open("rb") as stream:
                hashes[item.name] = hashlib.file_digest(stream, "sha256").hexdigest()
    data = dict(
        metadata,
        kidepolku=version("kidepolku"),
        finished_at=datetime.now(UTC).isoformat(),
        sha256=hashes,
        results=[
            dict(
                name=r.name,
                unit=str(r.unit),
                value=r.value.value,
                uncertainty=r.uncertainty.value if r.uncertainty is not None else None,
                method=r.uncertainty_note,
            )
            for r in results
        ],
    )
    (directory / "provenance.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


def _read_trajectory(directory: Path, trajectory: Path) -> "Trajectory":
    from .trajectory import Trajectory

    if trajectory.name != "trajectory.dcd":
        raise ValueError("Only mapped OpenMM trajectories support this reader.")
    metadata = json.loads((directory / "provenance.json").read_bytes())
    if metadata.get("trajectory_mapping") != "trajectory.dcd.atoms.json":
        raise ValueError("Missing OpenMM writer mapping in provenance.")
    trace = Trajectory.open(directory / "system.pdb", trajectory)
    if any(
        metadata["sha256"].get(name) != digest
        for name, digest in trace.files_sha256.items()
    ):
        raise ValueError("Trajectory files differ from recorded SHA-256 hashes.")
    return trace


@dataclass(frozen=True)
class Dynamics:
    """A local trajectory and estimates from the sampled production interval."""

    directory: Path
    trajectory: Path
    temperature: Result
    pressure: Result
    potential_energy: Result
    kinetic_energy: Result
    total_energy: Result

    thermo: tuple[Thermo, ...] = field(default=(), kw_only=True, repr=False)
    timestep: Quantity | None = field(default=None, kw_only=True)

    def diagnose(self, observable: str, *, discard: int = 0) -> Diagnostics:
        """Review the saved series with an explicit discard in samples."""
        if self.timestep is None or not self.thermo:
            raise ValueError("This run has no shared thermodynamic series.")
        return diagnose_thermo(self.thermo, self.timestep, observable, discard)

    def read_trajectory(self) -> "Trajectory":
        """Read the labelled OpenMM LJ recording and verify all three writer hashes."""
        return _read_trajectory(self.directory, self.trajectory)

    @property
    def results(self) -> tuple[Result, ...]:
        """Return the five common observables."""
        return (
            self.temperature,
            self.pressure,
            self.potential_energy,
            self.kinetic_energy,
            self.total_energy,
        )


def estimate(name: str, values: list[float], unit: Unit, block: int = 10) -> Result:
    """Discard the initial fifth, then use complete blocks only for long series."""
    if not values or not all(math.isfinite(x) for x in values):
        raise ValueError(f"No valid finite time series for {name}.")
    skipped = len(values) // 5
    retained = values[skipped:]
    n = len(retained) // block
    error = None
    if n >= 5 and n * block >= 50:
        retained = retained[: n * block]
        means = [
            statistics.fmean(retained[i : i + block])
            for i in range(0, len(retained), block)
        ]
        se = statistics.stdev(means) / math.sqrt(n)
        if se > 0:
            error = se * unit
    method = (
        f"Block SE from {n} blocks of {block}. Independence unverified."
        if error is not None
        else "SE unavailable. Too few samples or distinct blocks. Run longer."
    )
    note = f"Skipped {skipped} initial samples. Used {len(retained)} of {len(values)}. {method}"
    return Result(name, statistics.fmean(retained) * unit, error, note)
