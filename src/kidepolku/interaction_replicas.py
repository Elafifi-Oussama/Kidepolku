"""Compare OpenMM interaction occupancies across independently prepared complexes."""

from __future__ import annotations

import gzip
import json
from collections.abc import Sequence
from hashlib import sha256
from pathlib import Path

from ._complex_interactions import _residue_totals
from ._complex_stability import checked
from ._replica_stats import estimate
from .complex_md import ComplexRun, Data
from .replicas import _fingerprint


def _digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def _native(run: ComplexRun, name: str, seed: int | None) -> str:
    """Compare native parameters after verifying and masking only the RNG seed."""
    xml = gzip.decompress((run.directory / name).read_bytes())
    if seed is not None:
        field = f'randomSeed="{seed}"'.encode()
        if xml.count(field) != 1:
            raise ValueError(f"Recorded seed disagrees with {name}.")
        xml = xml.replace(field, b'randomSeed="SEED"')
    return sha256(xml).hexdigest()


def _protocol(run: ComplexRun) -> Data:
    p = run.provenance
    stage = p.get("equilibration")
    if "extension" in p:
        raise ValueError(
            "NPT extensions continue one trajectory. Use independent startups."
        )
    if "placed.sdf" not in p["sha256"]:
        raise ValueError("Each replica must retain the original placed.sdf.")
    system = p["system"]
    labels = json.loads((run.directory / "trajectory.dcd.atoms.json").read_bytes())["atoms"]
    solute = labels[: system["protein_sites"]] + labels[system["ligand_first_index"] :]
    native = {
        "integrator": _native(run, "integrator.xml.gz", p["thermostat_seed"]),
        "system": _native(run, "system.xml.gz", stage["barostat_seed"] if stage else None),
    }
    if stage:
        native["npt"] = _native(run, "system-npt.xml.gz", stage["barostat_seed"])
    return dict(
        review=p["review"],
        system=system,
        solute_sha256=_fingerprint(solute),
        placed_sha256=p["sha256"]["placed.sdf"],
        native_sha256=native,
        minimization={
            k: p["minimization"][k] for k in ("max_iterations", "tolerance_kJ_mol_nm")
        },
        **{
            k: p[k]
            for k in (
                "steps",
                "every",
                "timestep_fs",
                "box_nm",
                "integrator",
                "friction_per_ps",
                "platform",
                "versions",
                "dof",
            )
        },
        conditioning=(
            {
                k: stage[k]
                for k in (
                    "nvt_steps",
                    "npt_steps",
                    "target_K",
                    "target_bar",
                    "frequency",
                    "parent_time_ps",
                )
            }
            if stage
            else None
        ),
    )


def _member(run: ComplexRun, parent: ComplexRun | None) -> tuple[Data, Data]:
    info = run.provenance
    phase = info.get("equilibration")
    if "extension" in info:
        raise ValueError(
            "NPT extensions continue one trajectory. Use independent startups."
        )
    if bool(phase) != (parent is not None):
        raise ValueError(
            "Compare startups together or supply matching startups for every conditioning run."
        )
    start = parent if parent is not None else run
    p = start.provenance
    if "equilibration" in p or "extension" in p:
        raise ValueError("Supply the original startup for each independent run.")
    seed = p["ion_seed"]
    streams = [seed, p["thermostat_seed"], p["velocity_seed"]]
    if any(type(x) is not int or not 1 <= x < 2**31 for x in streams) or streams != [
        seed,
        seed + 1,
        seed + 2,
    ]:
        raise ValueError("Invalid startup seeds.")
    protocol = dict(startup=_protocol(start))
    entry = dict(
        seed=seed,
        startup_sha256=_digest(start.directory / "complex.json"),
        startup_files=p["sha256"],
        source_sha256=_digest(run.directory / "complex.json"),
        files=info["sha256"],
        streams=streams,
        minimization=p["minimization"]["status"],
    )
    if phase:
        streams.extend([info["thermostat_seed"], phase["barostat_seed"]])
        if (
            any(type(x) is not int or not 1 <= x < 2**31 for x in streams)
            or streams[4] != streams[3] + 1
            or phase["parent_sha256"] != entry["startup_sha256"]
            or phase["parent_state_sha256"] != p["sha256"]["final.xml.gz"]
            or phase["parent_time_ps"] != start.samples[-1].time.value
            or phase["nvt_steps"] + phase["npt_steps"] != info["steps"]
            or phase["nvt_steps"] % info["every"]
            or not 0 < phase["nvt_steps"] < info["steps"]
            or any(
                info[k] != p[k]
                for k in ("system", "versions", "ion_seed", "velocity_seed", "box_nm")
            )
            or any(
                info["review"][k] != v
                for k, v in p["review"].items()
                if k not in ("protocol", "limits")
            )
        ):
            raise ValueError("Conditioning run and original startup do not match.")
        protocol["continuation"] = _protocol(run)
        for key in ("solute_sha256", "placed_sha256"):
            if protocol["startup"][key] != protocol["continuation"][key]:
                raise ValueError("Solute identity or placed ligand changed after startup.")
    return protocol, entry


def _check_members(members: list[tuple[Data, Data]]) -> None:
    seen: set[int] = set()
    hashes: set[str] = set()
    expected = _fingerprint(members[0][0])
    for protocol, entry in members:
        if _fingerprint(protocol) != expected:
            raise ValueError(
                "Replica protocol mismatch. Check pose, atom order, model, phase and sampling settings."
            )
        streams = entry["streams"]
        if len(set(streams)) != len(streams) or seen.intersection(streams):
            raise ValueError(
                "Duplicate or overlapping random seeds. Start each replica with fresh streams."
            )
        seen.update(streams)
        evidence = {
            entry[key][file]
            for key in ("startup_files", "files")
            for file in ("initial.xml.gz", "final.xml.gz", "samples.csv", "trajectory.dcd")
        }
        if hashes & evidence:
            raise ValueError(
                "Duplicate trajectory, sample record or state. Select independent replicas."
            )
        hashes.update(evidence)


def _events(run: ComplexRun, entry: Data) -> Data:
    direct = run.interactions()
    for stage in direct["stages"]:
        stage.pop("view")
    water = run.water_bridges()
    if not direct["source_sha256"] == water["source_sha256"] == entry["source_sha256"]:
        raise ValueError("Replica evidence changed during analysis.")
    for dry, wet in zip(direct["stages"], water["stages"], strict=True):
        if any(dry[k] != wet[k] for k in ("ensemble", "steps", "times_ps", "frames")):
            raise ValueError("Direct and water measurements must use the same frames.")
        # O serials are local to one solvent preparation. Compare only solute endpoints.
        dry["pairs"]["water_bridge"] = wet["connections"]
        dry["residues"]["water_bridge"] = _residue_totals(wet["connections"], dry["frames"])
    direct["rules"]["water_bridge"] = water["rules"]["bridge"]
    return direct


def _summary(frames: list[list[int]], count: int) -> Data:
    values = [len(indices) / count for indices in frames]
    mean, sem, lo, hi = estimate(values)
    return dict(
        frames=frames,
        occupancies=values,
        replicas_with_hits=sum(bool(x) for x in frames),
        mean=mean,
        sem=sem,
        interval95=[lo, hi] if sem else None,
    )


def _rows(groups: list[list[Data]], count: int) -> list[Data]:
    by_site: dict[tuple[str, tuple[int, ...]], Data] = {}
    for i, group in enumerate(groups):
        for row in group:
            ids = row.get("serials", [])
            key = row["residue"], tuple(ids)
            if key not in by_site:
                by_site[key] = dict(
                    residue=key[0],
                    serials=ids,
                    sites=row.get("sites", []),
                    frames=[[] for _ in groups],
                )
            item = by_site[key]
            if item["sites"] != row.get("sites", []) or item["frames"][i]:
                raise ValueError("Ambiguous or inconsistent interaction site identity.")
            item["frames"][i] = row["frames"]
    for item in by_site.values():
        item.update(_summary(item["frames"], count))
    return sorted(by_site.values(), key=lambda r: (-r["mean"], r["residue"], r["serials"]))


def _phase(phases: tuple[Data, ...]) -> Data:
    first = phases[0]
    keys = ("ensemble", "steps", "times_ps", "frames")
    if any(
        any(p[k] != first[k] for k in keys) or p["pairs"].keys() != first["pairs"].keys()
        for p in phases[1:]
    ):
        raise ValueError("Replica phases, clocks and interaction classes must match.")
    count = first["frames"]
    classes = {}
    for kind in first["pairs"]:
        residues = [p["residues"][kind] for p in phases]
        hits = [sorted({i for r in group for i in r["frames"]}) for group in residues]
        classes[kind] = dict(
            overall=_summary(hits, count),
            residues=_rows(residues, count),
            sites=_rows([p["pairs"][kind] for p in phases], count),
        )
    return dict(classes=classes, **{k: first[k] for k in keys})


def _verified_replicas(
    runs: Sequence[ComplexRun], startups: Sequence[ComplexRun]
) -> tuple[Data, list[Data]]:
    """Verify the same OpenMM protocol and independent startup lineage for each run."""
    if len(runs) < 2 or any(not isinstance(r, ComplexRun) for r in (*runs, *startups)):
        raise ValueError("Select at least two verified, independently seeded complex runs.")
    if startups and len(startups) != len(runs):
        raise ValueError("Supply exactly one original startup per conditioning run.")
    members = [
        _member(checked(r), checked(startups[i]) if startups else None)
        for i, r in enumerate(runs)
    ]
    _check_members(members)
    return members[0][0], [item for _, item in members]


def compare_interactions(*runs: ComplexRun, startups: Sequence[ComplexRun] = ()) -> Data:
    """Compare direct and water-mediated geometry by phase with one vote per run.

    Supply two or more independent startup runs, or conditioning runs plus the
    corresponding original startups in the same order. No simulation is launched.
    """
    common, entries = _verified_replicas(runs, startups)
    reports = [_events(r, e) for r, e in zip(runs, entries, strict=True)]
    rules = reports[0]["rules"]
    protocol = dict(
        **common, rules=rules, mdtraj=reports[0]["mdtraj"], rdkit=reports[0]["rdkit"]
    )
    return dict(
        protocol=protocol,
        protocol_sha256=_fingerprint(protocol),
        replicas=entries,
        stages=[
            _phase(group) for group in zip(*(r["stages"] for r in reports), strict=True)
        ],
        method="Equal mean of saved-frame fractions. SEM across independent runs. Unclipped 95% Student t intervals with n−1 degrees of freedom. Zero spread leaves uncertainty unresolved.",
        limits="Short, correlated samples. Few replicas and bounded fractions make intervals fragile. One frame counts once per row. Missing hits count as zero. Neither equilibrium nor binding strength is established.",
    )
