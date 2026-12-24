"""Movement of a fixed set of pocket residues in verified OpenMM complex runs."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import asdict

from ._pocket import (
    Frame,
    Window,
    approach,
    backbone,
    ca_flex,
    chi1,
    compactness,
    correlation,
    episodes,
    pair_distances,
    retention,
    sidechain,
)
from ._replica_stats import estimate
from .complex_md import ComplexRun, Data
from .interaction_replicas import _verified_replicas
from .ligand_stability import _aligned
from .replicas import _fingerprint

_TOOLS = {
    "ca_rmsf": ca_flex,
    "sidechain_rmsf": sidechain,
    "backbone_rmsd": backbone,
    "chi1_shift": chi1,
    "ligand_distance": approach,
    "contact_retention": retention,
    "contact_streak": episodes,
    "pair_distance_sd": pair_distances,
    "correlation": correlation,
    "radius_of_gyration": compactness,
}
_METHOD = (
    "Select up to six nearest protein residues by minimum heavy-atom distance to "
    "the ligand at step zero of the lowest startup seed. Keep them fixed. Fit "
    "each continuous complex to its own step zero using all protein Cα sites "
    "with equal weights. Keep NVT and NPT separate without resetting the origin."
)
_LIMITS = (
    "Short correlated samples. Motion depends on the global fit and chosen residues. "
    "The selected sites need not cover the whole pocket. These measurements cannot "
    "establish equilibrium, affinity, causation or contact lifetimes."
)


def _coordinates(frame: Data) -> Frame:
    return tuple((x, y, z) for x, y, z in frame["points_nm"].tolist())


def _window(view: Data, reference: Frame, frames: list[Data]) -> Window:
    sites: dict[str, dict[str, int]] = {label: {} for label in view["residues"]}
    ligand: list[int] = []
    serials = []
    for i, atom in enumerate(view["atoms"]):
        serials.append(atom["serial"])
        if atom["ligand"]:
            ligand.append(i)
            continue
        residue = sites[atom["residue"]]
        name = atom["name"]
        if name in residue:
            raise ValueError("Duplicate atom name in a selected pocket residue.")
        residue[name] = i
    if len(sites) < 2 or not ligand or any("CA" not in s for s in sites.values()):
        raise ValueError("Select a ligand and at least two residues with Cα atoms.")
    if len(frames) < 2:
        raise ValueError("Pocket motion needs at least two samples per phase.")
    return Window(
        residues=sites,
        ligand=tuple(ligand),
        serials=tuple(serials),
        reference=reference,
        frames=tuple(_coordinates(f) for f in frames),
        times_ps=tuple(f["time_ps"] for f in frames),
    )


def _measure(data: Data, selection_seed: int) -> Data:
    view = data["view"]
    view["method"] = (
        "Fixed heavy-atom selection. Only display coordinates are rounded to "
        "0.00001 nm. Links omit bond order."
    )
    reference = _coordinates(data["stages"][0]["frames"][0])
    for phase in data["stages"]:
        window = _window(view, reference, phase["frames"])
        phase["metrics"] = {
            key: [asdict(row) for row in tool.measure(window)]
            for key, tool in _TOOLS.items()
        }
        for f in phase["frames"]:
            f["points_nm"] = f["points_nm"].round(5).tolist()
    return dict(
        data,
        tools={
            key: dict(title=tool.TITLE, unit=tool.UNIT, method=tool.METHOD)
            for key, tool in _TOOLS.items()
        },
        selection_seed=selection_seed,
        method=_METHOD,
        limits=_LIMITS,
    )


def analyze(run: ComplexRun) -> Data:
    """Measure all ten observables using this run's step-zero pocket."""
    data = _aligned(run)
    return _measure(data, data["seed"])


def _combine(rows: tuple[Data, ...]) -> Data:
    sites = rows[0]["sites"]
    if any(row["sites"] != sites for row in rows):
        raise ValueError("Pocket comparison requires identical sites in the same order.")
    values = [row["value"] for row in rows]
    if None in values:
        return dict(
            sites=sites,
            values=values,
            mean=None,
            sem=None,
            interval95=None,
            note="At least one run has no value. No runs were dropped.",
        )
    mean, sem, low, high = estimate(values)
    return dict(
        sites=sites,
        values=values,
        mean=mean,
        sem=sem,
        interval95=[low, high] if sem else None,
        note="" if sem else "No observed spread. Interval unresolved.",
    )


def _compare(phases: tuple[Data, ...]) -> Data:
    def clock(p: Data) -> list[tuple[int, float]]:
        return [(f["step"], f["time_ps"]) for f in p["frames"]]

    first = phases[0]
    if any(p["ensemble"] != first["ensemble"] or clock(p) != clock(first) for p in phases):
        raise ValueError("Pocket comparisons require matching phases and times.")
    return dict(
        ensemble=first["ensemble"],
        metrics={
            key: [
                _combine(rows)
                for rows in zip(*(p["metrics"][key] for p in phases), strict=True)
            ]
            for key in _TOOLS
        },
    )


def compare_pocket_dynamics(*runs: ComplexRun, startups: Sequence[ComplexRun] = ()) -> Data:
    """Compare corresponding residues across independent replicas in input order.

    Select once using the lowest startup seed, independent of argument order.
    Supply same-order parents when comparing NVT + NPT conditioning runs.
    """
    common, entries = _verified_replicas(runs, startups)
    order = sorted(range(len(runs)), key=lambda i: entries[i]["seed"])
    seed = entries[order[0]]["seed"]
    reports: list[Data] = [{} for _ in runs]
    residues: list[str] | None = None
    for i in order:
        report = _measure(_aligned(runs[i], residues), seed)
        if report["source_sha256"] != entries[i]["source_sha256"]:
            raise ValueError("Pocket evidence changed during comparison.")
        if residues is None:
            residues = report["view"]["residues"]
        elif report["view"]["atoms"] != reports[order[0]]["view"]["atoms"]:
            raise ValueError("Pocket atom identities or order differ across runs.")
        reports[i] = report
    protocol = dict(
        **common,
        selection_seed=seed,
        residues=residues,
        method=_METHOD,
        tools=reports[0]["tools"],
        mdtraj=reports[0]["mdtraj"],
        numpy=reports[0]["numpy"],
    )
    return dict(
        protocol=protocol,
        protocol_sha256=_fingerprint(protocol),
        replicas=entries,
        runs=reports,
        comparisons=[
            _compare(group) for group in zip(*(r["stages"] for r in reports), strict=True)
        ],
        method=(
            "Equal weight per run summary and between-run SEM by phase. "
            "Unclipped 95% Student t intervals with n−1 degrees of freedom. "
            "Few runs give fragile estimates. No pooling of frames."
        ),
    )
