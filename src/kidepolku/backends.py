"""Planning adapters. Neither built-in adapter runs commands or contacts a cluster."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import TYPE_CHECKING, Protocol

from .ensembles import NPT, NVT
from .report import Report
from .units import K, Pa, fs

if TYPE_CHECKING:
    from .simulation import Simulation


class Backend(Protocol):
    """Render a plan after Simulation.run has validated the inputs."""

    def render(self, simulation: Simulation, steps: int) -> str | None:
        """Return a script or None without executing the plan."""
        ...


@dataclass(frozen=True)
class DryRun:
    """A checked plan with optional scheduler text and no trajectory."""

    simulation: Simulation = field(repr=False)
    steps: int
    backend: Backend
    report: Report
    script: str | None
    created_at: datetime = field(default_factory=lambda: datetime.now(UTC))

    def write_script(self, path: str | Path) -> Path:
        """Write the rendered script as plain text, without submission."""
        if self.script is None:
            raise ValueError(
                "This backend has no batch script. Choose Slurm for a template."
            )
        target = Path(path)
        target.write_text(self.script, encoding="utf-8", newline="\n")
        return target

    def export_provenance(self, path: str | Path) -> Path:
        """Write the inputs, environment and plan settings to a JSON record."""
        from .provenance import Provenance

        return Provenance(self).export(path)


@dataclass(frozen=True)
class Local:
    """Plan a local check for the same simulation specification."""

    def render(self, simulation: Simulation, steps: int) -> None:
        """Produce no scheduler script for local dry runs."""
        return None


@dataclass(frozen=True)
class Slurm:
    """Render a non-submitting Slurm template with a CSC account placeholder."""

    nodes: int = 1
    time: str = "00:15:00"

    def __post_init__(self) -> None:
        if type(self.nodes) is not int or self.nodes < 1:
            raise ValueError("Request a positive integer number of Slurm nodes.")
        if (
            not isinstance(self.time, str)
            or not re.fullmatch(r"[0-9]{2}:[0-5][0-9]:[0-5][0-9]", self.time)
            or self.time == "00:00:00"
        ):
            raise ValueError("Set a positive Slurm wall time in HH:MM:SS, e.g. 02:00:00.")

    @property
    def partition(self) -> str:
        """Suggest a Puhti-style partition for review against current site rules."""
        return "small" if self.nodes == 1 else "large"

    def render(self, simulation: Simulation, steps: int) -> str:
        """Render only validated numeric settings and fixed labels into shell text."""
        ensemble = simulation.ensemble
        name = (
            "NPT"
            if isinstance(ensemble, NPT)
            else "NVT"
            if isinstance(ensemble, NVT)
            else "NVE"
        )
        lines = [
            "#!/bin/bash",
            "#SBATCH --job-name=kidepolku-check",
            "#SBATCH --account=project_XXXXXXX",
            f"#SBATCH --partition={self.partition}",
            f"#SBATCH --nodes={self.nodes}",
            "#SBATCH --ntasks-per-node=1",
            f"#SBATCH --time={self.time}",
            "#SBATCH --output=kidepolku-%j.out",
            "",
            "# DRY RUN ONLY. Review partition, allocation and resource limits before any future use.",
            f"# Molecules: {len(simulation.system.molecules)} | Atoms: {simulation.system.inspect().atoms}",
            f"# Box (nm): {' '.join(format(v, '.12g') for v in simulation.system.box.lengths_nm)}",
            f"# Ensemble: {name} | Timestep: {simulation.timestep.to(fs)} | Steps: {int(steps)}",
            f"# Seed: {int(simulation.seed) if simulation.seed is not None else 'missing'}",
        ]
        if isinstance(ensemble, (NVT, NPT)) and ensemble.temperature is not None:
            lines.append(f"# Temperature: {ensemble.temperature.to(K)}")
        if isinstance(ensemble, NPT) and ensemble.pressure is not None:
            lines.append(f"# Pressure: {ensemble.pressure.to(Pa)}")
        lines.extend(
            [
                "set -euo pipefail",
                "printf '%s\\n' 'Kidepolku dry run only. No dynamics or submission.'",
                "",
            ]
        )
        return "\n".join(lines)
