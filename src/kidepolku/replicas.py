"""Checked, local aggregation of independently seeded LAMMPS LJ records."""

from __future__ import annotations

import hashlib
import json
import math
import statistics
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

from ._replica_stats import distances, estimate, t95
from .diagnostics import Diagnostics, diagnose
from .lammps.parse import parse_thermo
from .lammps.runner import INPUTS, OUTPUTS, _hashes
from .units import Quantity, Unit, fs

_COLUMNS = {"temperature", "pressure", "potential_energy", "kinetic_energy", "total_energy"}


def _canonical(value: object) -> str:
    return json.dumps(value, sort_keys=True, allow_nan=False, separators=(",", ":"))


def _fingerprint(value: object) -> str:
    return hashlib.sha256(_canonical(value).encode()).hexdigest()


@dataclass(frozen=True)
class Replica:
    """One completed directory. start_step is inclusive, keep_every counts rows."""

    directory: Path | str
    observable: str
    unit: Unit
    start_step: int = 0
    keep_every: int = 1

    def __post_init__(self) -> None:
        if self.observable not in _COLUMNS or not isinstance(self.unit, Unit):
            raise ValueError("Choose a supported thermo observable and an explicit unit.")
        if type(self.start_step) is not int or self.start_step < 0:
            raise ValueError("Choose a nonnegative integer start_step.")
        if type(self.keep_every) is not int or self.keep_every < 1:
            raise ValueError("Choose a positive integer keep_every.")


@dataclass(frozen=True)
class ReplicaRecord:
    """Verified series and diagnostic evidence from one complete source record."""

    seed: int
    protocol: dict[str, object]
    files_sha256: dict[str, str]
    series_sha256: str
    values: tuple[Quantity, ...]
    keep_every: int
    summary: Diagnostics

    @property
    def protocol_sha256(self) -> str:
        """Fingerprint the common settings, independent of seed and thinning."""
        return _fingerprint(self.protocol)

    def _entry(self, score: float | None, reason: str | None) -> dict[str, object]:
        return {
            "seed": self.seed,
            "protocol_sha256": self.protocol_sha256,
            "files_sha256": self.files_sha256,
            "full_series_sha256": self.series_sha256,
            "keep_every": self.keep_every,
            "values": [v.value for v in self.values],
            "unit": self.values[0].unit.symbol,
            "diagnostics": self.summary.provenance,
            "distance_sem": "infinite" if score == math.inf else score,
            "outlier": score is not None and score > 3,
            "exclusion_reason": reason,
        }


def _protocol(
    spec: Replica, record: dict[str, Any], script: str, log: str
) -> dict[str, object]:
    inputs, backend = record["inputs"], record["backend"]
    ensemble = inputs["ensemble"]
    if (
        record["schema_version"] != 2
        or record["mode"] != "local-execution"
        or not record["finished_at"]
        or backend["name"] != "LAMMPS"
        or backend["units"] != "real"
        or inputs["potential"]["name"] != "lj/cut"
        or ensemble["name"] not in ("NVE", "NVT")
        or not inputs["molecules"]
        or not inputs["box_nm"]
    ):
        raise ValueError("Use completed Kidepolku LAMMPS LJ runs with seeded velocities.")
    seed, steps, stride = record["seed"], record["steps"], backend["thermo_every"]
    if (
        any(type(x) is not int or x < 1 for x in (seed, steps, stride))
        or seed > 900_000_000
    ):
        raise ValueError("Invalid seed, run length or sampling interval.")
    if steps % stride or spec.start_step % stride or spec.start_step >= steps:
        raise ValueError("Require a regular thermo grid with both window endpoints.")
    if (steps - spec.start_step) % (stride * spec.keep_every):
        raise ValueError("Thinning must preserve both window endpoints.")
    nvt = ensemble["name"] == "NVT"
    temp = ensemble["temperature_K" if nvt else "initial_temperature_K"]
    dt = inputs["timestep_fs"]
    velocity = f"velocity all create {temp:.16g} {seed} mom yes rot no dist gaussian"
    integrator = (
        f"nvt temp {temp:.16g} {temp:.16g} {backend['damping_fs']:.16g}" if nvt else "nve"
    )
    commands = script.splitlines()
    echoed = log.splitlines()
    if not echoed or echoed[0] != record["engine_version"]:
        raise ValueError("The engine version differs from the log.")
    for command in (
        velocity,
        f"thermo {stride}",
        f"run {steps}",
        f"timestep {dt:.16g}",
        f"fix integrate all {integrator}",
    ):
        prefix = command.split()[0] + " "
        if any(
            [s for s in lines if s.startswith(prefix)] != [command]
            for lines in (commands, echoed)
        ):
            raise ValueError(f"Protocol or seed mismatch in {prefix.strip()} command.")
    # LAMMPS interleaves its own messages with the echoed input commands.
    stream = iter(echoed)
    if not all(line in stream for line in commands if line and not line.startswith("#")):
        raise ValueError("The log does not echo the recorded input commands in order.")
    # Only the seed is variable in the generated LJ input. Keep all other commands.
    normalized = script.replace(velocity, velocity.replace(f" {seed} mom", " SEED mom"))
    return {
        "inputs_sha256": _fingerprint(inputs),
        "system_data_sha256": record["files_sha256"]["system.data"],
        "normalized_script_sha256": hashlib.sha256(normalized.encode()).hexdigest(),
        "ensemble": ensemble,
        "timestep_fs": dt,
        "steps": steps,
        "backend": backend,
        "engine_version": record["engine_version"],
        "package_source_sha256": record["package_source_sha256"],
        "observable": spec.observable,
        "unit": asdict(spec.unit),
        "start_step": spec.start_step,
    }


def _read(spec: Replica) -> ReplicaRecord:
    root = Path(spec.directory)
    raw = (root / "provenance.json").read_bytes()
    record = json.loads(raw)
    hashes = _hashes(root, INPUTS + OUTPUTS)
    if hashes != record["files_sha256"]:
        raise ValueError("Replica file hashes disagree with the completed run.")
    script = (root / "in.lammps").read_text(encoding="utf-8")
    log = (root / "log.lammps").read_text(encoding="utf-8")
    protocol = _protocol(spec, record, script, log)
    stride = record["backend"]["thermo_every"]
    rows = parse_thermo(root / "log.lammps")
    if len(rows) != record["steps"] // stride + 1 or any(
        r.step != i * stride for i, r in enumerate(rows)
    ):
        raise ValueError("Gap or unexpected step in the complete replica series.")
    series = tuple(getattr(r, spec.observable).to(spec.unit) for r in rows)
    values = series[spec.start_step // stride :: spec.keep_every]
    interval = stride * spec.keep_every * record["inputs"]["timestep_fs"] * fs
    summary = diagnose(values, interval=interval)
    hashes["provenance.json"] = hashlib.sha256(raw).hexdigest()
    return ReplicaRecord(
        record["seed"],
        protocol,
        hashes,
        _fingerprint([x.value for x in series]),
        values,
        spec.keep_every,
        summary,
    )


@dataclass(frozen=True)
class ReplicaResult:
    """Equal-weight estimate with all submitted records, including exclusions."""

    replicas: tuple[ReplicaRecord, ...]
    mean: Quantity
    sem: Quantity
    interval95: tuple[Quantity, Quantity]
    typical_within_sem: Quantity
    distances_sem: dict[int, float | None]
    excluded: dict[int, str]
    warnings: tuple[str, ...]

    @property
    def outliers(self) -> tuple[int, ...]:
        """Seeds flagged against peers before any exclusion."""
        return tuple(
            seed for seed, d in self.distances_sem.items() if d is not None and d > 3
        )

    @property
    def provenance(self) -> dict[str, object]:
        """JSON-ready manifest with original evidence and analysis decisions."""
        n = len(self.replicas) - len(self.excluded)
        return {
            "schema": "kidepolku.replicas.v1",
            "protocol": self.replicas[0].protocol,
            "replicas": [
                r._entry(self.distances_sem[r.seed], self.excluded.get(r.seed))
                for r in self.replicas
            ],
            "method": "Equal mean of replica means, sample SD / sqrt(n), two-sided Student t",
            "outlier_rule": "Absolute leave-one-out contrast > 3 prediction SEs before exclusions",
            "count": n,
            "descriptive_only": any(
                r.summary.warnings for r in self.replicas if r.seed not in self.excluded
            )
            or self.sem.value == 0,
            "confidence_level": 0.95,
            "df": n - 1,
            "t_critical": t95(n - 1),
            "mean": self.mean.value,
            "sem": self.sem.value,
            "interval95": [q.value for q in self.interval95],
            "median_within_corrected_sem_diagnostic": self.typical_within_sem.value,
            "unit": self.mean.unit.symbol,
            "warnings": self.warnings,
        }

    def export_provenance(self, path: str | Path) -> Path:
        """Save the complete manifest without embedding local paths."""
        target = Path(path)
        with target.open("x", encoding="utf-8") as stream:
            json.dump(self.provenance, stream, indent=2, allow_nan=False)
            stream.write("\n")
        return target

    @classmethod
    def recheck(cls, path: str | Path, directories: Sequence[str | Path]) -> ReplicaResult:
        """Read the original directories in manifest order and compare all evidence."""
        saved = json.loads(Path(path).read_bytes())
        if not isinstance(saved, dict) or saved.get("schema") != "kidepolku.replicas.v1":
            raise ValueError("Expected a V07 replica manifest.")
        protocol = saved["protocol"]
        u = protocol["unit"]
        unit = Unit(u["symbol"], tuple(u["dimensions"]), u["exponent"])
        specs = []
        excluded = {}
        for folder, row in zip(directories, saved["replicas"], strict=True):
            specs.append(
                Replica(
                    folder,
                    protocol["observable"],
                    unit,
                    protocol["start_step"],
                    row["keep_every"],
                )
            )
            if row["exclusion_reason"] is not None:
                excluded[row["seed"]] = row["exclusion_reason"]
        result = combine_replicas(specs, exclude=excluded)
        if _canonical(result.provenance) != _canonical(saved):
            raise ValueError("Replica manifest differs from the recomputed evidence.")
        return result


def combine_replicas(
    replicas: Sequence[Replica], *, exclude: Mapping[int, str] | None = None
) -> ReplicaResult:
    """Check all submitted runs, then combine with one vote per retained seed."""
    if len(replicas) < 2:
        raise ValueError("Supply at least two independent replicas.")
    try:
        records = tuple(_read(spec) for spec in replicas)
    except (KeyError, TypeError, OSError) as exc:
        raise ValueError(f"Missing or invalid replica evidence: {exc}") from exc
    seeds: set[int] = set()
    seen: set[str] = set()
    protocol = records[0].protocol_sha256
    for row in records:
        if row.seed in seeds:
            raise ValueError(f"Duplicate seed {row.seed}.")
        seeds.add(row.seed)
        if row.protocol_sha256 != protocol:
            raise ValueError(f"Protocol fingerprint mismatch at seed {row.seed}.")
        evidence = {row.files_sha256[name] for name in OUTPUTS} | {row.series_sha256}
        if seen.intersection(evidence):
            raise ValueError(f"Duplicate output file or series hash at seed {row.seed}.")
        seen.update(evidence)
    excluded = dict(exclude or {})
    for seed, reason in excluded.items():
        if type(seed) is not int or seed not in seeds:
            raise ValueError("Exclusion must identify a submitted seed.")
        if not isinstance(reason, str) or not reason.strip():
            raise ValueError("Excluding a replica requires a reason.")
    kept = [row for row in records if row.seed not in excluded]
    mean, sem, lo, hi = estimate([r.summary.mean.value for r in kept])
    within = statistics.median(r.summary.corrected_sem.value for r in kept)
    scores = distances([r.summary.mean.value for r in records])
    issues = []
    if len(kept) < 10:
        issues.append(
            f"Few replicas ({len(kept)}). The 95% Student interval can be wide and fragile."
        )
    if not sem:
        issues.append(
            "Identical means. Zero observed spread does not establish zero uncertainty."
        )
    for row, score in zip(records, scores, strict=True):
        if score is not None and score > 3:
            action = "explicitly excluded" if row.seed in excluded else "retained"
            issues.append(
                f"Outlier seed {row.seed} at {score:.4g} contrast SEMs, {action}."
            )
        if row.summary.warnings and row.seed not in excluded:
            issues.append(
                f"Seed {row.seed} failed diagnostics. Treat estimates as descriptive only."
            )
    unit = replicas[0].unit
    result = ReplicaResult(
        records,
        mean * unit,
        sem * unit,
        (lo * unit, hi * unit),
        within * unit,
        {r.seed: score for r, score in zip(records, scores, strict=True)},
        excluded,
        tuple(issues),
    )
    if issues:
        warnings.warn(" ".join(issues), RuntimeWarning, stacklevel=2)
    return result
