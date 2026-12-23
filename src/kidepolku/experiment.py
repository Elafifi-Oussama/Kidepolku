"""Connect a simulation specification, research question and reviewable Markdown."""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path

from .academic import Citation, Claim, Hypothesis, Question, Result
from .backends import DryRun
from .ensembles import NPT, NVE, NVT
from .lammps.runner import LAMMPSRun
from .lj import LennardJones
from .report import Finding, Report
from .simulation import Simulation


@dataclass
class Experiment:
    """A research record tied to a single simulation setup and its seed."""

    question: Question | str
    hypothesis: Hypothesis | str
    simulation: Simulation
    seed: int | None = None
    results: list[Result] = field(default_factory=list)
    claims: list[Claim] = field(default_factory=list)
    citations: list[Citation] = field(default_factory=list)

    run: LAMMPSRun | None = None

    def __post_init__(self) -> None:
        if self.seed is None:
            self.seed = self.simulation.seed

    def add_result(self, result: Result) -> None:
        """Register a result for later claims, preserving its identity."""
        if not isinstance(result, Result):
            raise TypeError("Register a Result with a name, value and uncertainty.")
        if result not in self.results:
            self.results.append(result)

    def add_claim(self, text: str, evidence: list[Result] | None = None) -> None:
        """Link a statement to registered evidence, e.g. evidence=[density]."""
        self.claims.append(Claim(text, evidence or []))

    def add_citation(self, citation: Citation) -> None:
        """Attach a DOI reference for offline syntax checking."""
        self.citations.append(citation)

    @property
    def question_text(self) -> str:
        """Return the question text for either accepted constructor form."""
        return self.question if isinstance(self.question, str) else self.question.text

    @property
    def hypothesis_text(self) -> str:
        """Return the hypothesis text for either accepted constructor form."""
        return self.hypothesis if isinstance(self.hypothesis, str) else self.hypothesis.text

    def check(self) -> Report:
        """Run simulation checks and inspect the academic record for missing support."""
        report = self.simulation.check()
        for code, text in (
            ("question", self.question_text),
            ("hypothesis", self.hypothesis_text),
        ):
            if not text.strip():
                report.error(
                    code,
                    f"Missing research {code}.",
                    f"Write a clear {code} for the planned study.",
                )
        if self.seed != self.simulation.seed or (
            self.seed is not None and type(self.seed) is not int
        ):
            report.error(
                "seed.mismatch",
                "Experiment and simulation seeds differ.",
                "Omit the experiment seed to inherit the simulation seed.",
            )
        if self.run is not None:
            if self.simulation is not self.run.plan.simulation:
                report.error(
                    "run.mismatch",
                    "The trajectory belongs to another simulation.",
                    "Use the same simulation object that created the run.",
                )
            if any(result not in self.run.results for result in self.results):
                report.error(
                    "run.evidence",
                    "A result is outside this LAMMPS run.",
                    "Register the result object returned by this run.",
                )
        for index, result in enumerate(self.results, 1):
            _append(report, f"R{index}", result.check())
        for index, claim in enumerate(self.claims, 1):
            _append(report, f"C{index}", claim.check(self.results))
        for index, citation in enumerate(self.citations, 1):
            _append(report, f"Reference {index}", citation.check())
        return report

    def export_provenance(self, path: str | Path, plan: DryRun | LAMMPSRun) -> Path:
        """Link this draft and its numerical evidence to a matching checked plan."""
        from .provenance import Provenance

        return Provenance(plan, self).export(path)

    def export_evidence(self, result: Result, path: str | Path, *, stage: str) -> Path:
        """Bind one registered LAMMPS estimate to an observed ensemble stage in a new file."""
        from .lammps.runner import _hashes
        from .provenance import Provenance

        run = self.run
        if run is None or result not in self.results or result not in run.results:
            raise ValueError("Use a registered estimate from this completed LAMMPS run.")
        if stage != type(run.plan.simulation.ensemble).__name__:
            raise ValueError("Stage must match the executed ensemble.")
        data = Provenance(run, self).as_dict()
        source = (run.directory / "provenance.json").read_bytes()
        original = json.loads(source)
        # Compare the native record on its JSON representation (tuple/list boundary).
        current = json.loads(json.dumps(data, allow_nan=False))
        for key in (
            "schema_version",
            "mode",
            "created_at",
            "finished_at",
            "engine_version",
            "seed",
            "inputs",
            "backend",
            "steps",
            "files_sha256",
            "observables",
            "sampling",
        ):
            if original.get(key) != current[key]:
                raise ValueError(f"Original run differs at {key}.")
        if not {"trajectory.dump", "log.lammps"} <= run.hashes.keys() or any(
            Path(name).name != name or (run.directory / name).is_symlink()
            for name in run.hashes
        ):
            raise ValueError("Invalid run file inventory.")
        if _hashes(run.directory, tuple(run.hashes)) != run.hashes:
            raise ValueError("Changed source files. Refusing evidence substitution.")
        label = f"R{self.results.index(result) + 1}"
        evidence = dict(
            schema="kidepolku.evidence.v1",
            stage=stage,
            steps=[0, run.plan.steps],
            run_sha256=hashlib.sha256(source).hexdigest(),
            trajectory_sha256=run.hashes["trajectory.dump"],
            thermo_sha256=run.hashes["log.lammps"],
            registered_id=label,
            observable=result.name,
            estimate=original["observables"][result.name],
            method=result.uncertainty_note,
            sampling=original["sampling"],
            research=current["research"],
        )
        text = json.dumps(evidence, indent=2, sort_keys=True, allow_nan=False) + "\n"
        target = Path(path)
        with target.open("x", encoding="utf-8") as stream:
            stream.write(text)
        return target

    def to_paper_draft(self) -> str:
        """Return a Markdown draft with review problems and explicit evidence labels."""
        report = self.check()
        sim = self.simulation
        ensemble = sim.ensemble
        info = sim.system.inspect()
        lines = [
            "# Research draft",
            "",
            "> Setup only. Kidepolku has not run molecular dynamics."
            if self.run is None
            else f"> Local simulation using {self.run.engine_version}. Equilibration has not been established.",
            "",
            f"**Question** {self.question_text}",
            "",
            f"**Hypothesis** {self.hypothesis_text}",
            "",
            "## Methods",
            "",
            f"The specified periodic cell contains {info.molecules} molecules ({info.atoms} atoms) "
            f"in a volume of {info.volume}. The ensemble is {type(ensemble).__name__} "
            f"with a time step of {sim.timestep} and seed {sim.seed if sim.seed is not None else 'unspecified'}.",
        ]
        if isinstance(ensemble, (NVT, NPT)):
            lines.append(f"The target temperature is {ensemble.temperature}.")
        if isinstance(ensemble, NPT):
            lines.append(f"The target pressure is {ensemble.pressure}.")
        if self.run is not None:
            if isinstance(ensemble, NVE):
                lines.append(
                    f"The initial velocity temperature was {ensemble.initial_temperature}. No bath was applied."
                )
            plan = self.run.plan
            lj = sim.potential
            if isinstance(lj, LennardJones):
                lines.append(
                    f"The LJ parameters were epsilon {lj.epsilon}, sigma {lj.sigma} and cutoff {lj.cutoff}. Energy shifting was {'on' if lj.shift else 'off'}."
                )
            lines.append(
                f"LAMMPS used real units for {plan.steps} steps. Thermodynamic data were recorded every {plan.backend.thermo_every} steps. The analysis excluded steps through {self.run.sampling.discard_through_step}. Energies are given per mole of copies of the full cell."
            )
            lines.extend(self.run.sampling.warnings)
        lines.extend(["", "## Results", ""])
        for i, result in enumerate(self.results, 1):
            label = "" if result.check().ok else "**Incomplete** "
            lines.append(f"- **R{i}** {label}{result}")
        if not self.results:
            lines.append("No results recorded.")
        lines.extend(["", "## Claims", ""])
        for i, claim in enumerate(self.claims, 1):
            refs = [
                f"R{self.results.index(r) + 1}" for r in claim.evidence if r in self.results
            ]
            evidence = (
                ", ".join(refs) if claim.check(self.results).ok else "**Unsupported**"
            )
            lines.append(f"- **C{i}** {claim.text} ({evidence})")
        if not self.claims:
            lines.append("No claims recorded.")
        lines.extend(["", "## References", ""])
        for ref in self.citations:
            link = (
                f"https://doi.org/{ref.doi}" if ref.check().ok else "**DOI needs review**"
            )
            lines.append(f"- {ref.title} {link}".replace("-  ", "- ", 1))
        if not self.citations:
            lines.append("No references recorded.")
        if report.status != "ok":
            lines.extend(["", "## Review required", ""])
            lines.extend(f"- {f}" for f in report.findings if f.severity != "ok")
        return "\n".join(lines) + "\n"


def _append(target: Report, label: str, source: Report) -> None:
    for finding in source.findings:
        target.findings.append(
            Finding(
                finding.code, finding.severity, f"{label}: {finding.message}", finding.fix
            )
        )
