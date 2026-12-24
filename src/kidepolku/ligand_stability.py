"""Ligand motion in a fixed protein frame for verified solvated OpenMM complexes."""

from __future__ import annotations

import math
from collections.abc import Sequence
from hashlib import sha256
from importlib import import_module
from typing import Any

from ._alignment import _proper_rotation
from ._complex_interactions import _load, _residue
from ._complex_stability import _distances
from ._replica_stats import estimate
from .complex_md import ComplexRun, Data
from .interaction_replicas import _verified_replicas
from .replicas import _fingerprint
from .trajectory import AtomIdentity

_UNITS = {"pose_rmsd": "nm", "centroid_shift": "nm", "rotation": "deg", "shape_rmsd": "nm"}
_METHOD = (
    "Continuous coordinates. Fit all protein Cα sites to this run’s step zero. "
    "Fixed ligand heavy-atom order, equal weights and proper rotations. "
    "The orientation and residual shape use a second ligand-only fit. "
    "The original protein fit is retained for pose, centroid and display."
)
_LIMITS = (
    "Short, correlated samples. Motion relative to the starting structure cannot "
    "establish equilibrium, binding strength or residence time. Symmetry-related "
    "atoms are not exchanged. Flexibility can affect the fitted angle."
)


def _rms(np: Any, delta: Any) -> float:
    return float(np.sqrt(np.sum(delta**2, axis=1).mean()))


def _metrics(np: Any, current: Any, reference: Any) -> dict[str, float]:
    """The angle is the principal rotation magnitude, never a cumulative angle."""
    if len(reference) < 3 or current.shape != reference.shape:
        raise ValueError(
            "Ligand orientation requires at least three corresponding heavy atoms."
        )
    center, origin = current.mean(axis=0), reference.mean(axis=0)
    a, b = current - center, reference - origin
    fit = _proper_rotation(np, a.T @ b, unique=True)
    if fit is None:
        raise ValueError(
            "Ligand orientation is undefined for a collinear or ambiguous fit."
        )
    sine = float(np.linalg.norm(fit - fit.T)) / math.sqrt(8)
    cosine = (float(np.trace(fit)) - 1) / 2
    exact = np.array_equal(current, reference)
    return dict(
        pose_rmsd=_rms(np, current - reference),
        centroid_shift=float(np.linalg.norm(center - origin)),
        rotation=0.0 if exact else math.degrees(math.atan2(sine, cosine)),
        shape_rmsd=0.0 if exact else _rms(np, a @ fit - b),
    )


def _fit(np: Any, current: Any, reference: Any, ca: list[int]) -> Any:
    """Anchor a continuous copy on the protein without fitting out ligand motion."""
    target = reference[ca]
    mobile = current[ca]
    center, origin = mobile.mean(axis=0), target.mean(axis=0)
    fit = _proper_rotation(np, (mobile - center).T @ (target - origin), unique=True)
    if fit is None:
        raise ValueError("Protein Cα sites do not define a unique alignment.")
    return (current - center) @ fit + origin


def _pocket(
    np: Any,
    reference: Any,
    labels: list[AtomIdentity],
    protein: list[int],
    ligand: list[int],
    bonds: list[tuple[int, int]],
    fixed: Sequence[str] | None = None,
) -> tuple[Data, list[int]]:
    """Use a fixed selection across runs or choose by initial proximity."""
    distances = np.linalg.norm(
        reference[protein, None] - reference[None, ligand], axis=2
    ).min(axis=1)
    closest: dict[str, float] = {}
    for i, d in zip(protein, distances, strict=True):
        name = _residue(labels[i])
        closest[name] = min(closest.get(name, math.inf), float(d))
    residues = (
        list(fixed)
        if fixed is not None
        else sorted(closest, key=lambda r: (closest[r], r))[:6]
    )
    if not set(residues).issubset(closest):
        raise ValueError("Selected pocket residues are missing from this run.")
    keep = [i for i in protein if _residue(labels[i]) in residues] + ligand
    mapping = {i: j for j, i in enumerate(keep)}
    return dict(
        residues=residues,
        atoms=[
            dict(
                serial=labels[i].serial,
                name=labels[i].name,
                element=labels[i].element,
                residue=_residue(labels[i]),
                ligand=i in ligand,
            )
            for i in keep
        ],
        links=[[mapping[a], mapping[b]] for a, b in bonds if a in mapping and b in mapping],
        reference_nm=reference[keep].round(5).tolist(),
        method="Ligand and up to six closest protein residues at step zero. Heavy atoms only, display rounded to 0.00001 nm. Links omit bond order.",
    ), keep


def _aligned(run: ComplexRun, fixed: Sequence[str] | None = None) -> Data:
    """Verify and align once, retaining full precision for downstream measurements."""
    if "extension" in run.provenance:
        raise ValueError(
            "Select the startup or first NVT + NPT run. An extension lacks its step-zero DCD frame."
        )
    run, xyz, labels, bonds, protein, ligand, reader = _load(run)
    info = run.provenance
    np = import_module("numpy")
    ca = [i for i in protein.heavy if labels[i].name == "CA" and labels[i].element == "C"]
    if (
        len(ca) < 3
        or len(ca) != info["analysis"]["alpha_carbons"]
        or run.samples[0].step != 0
    ):
        raise ValueError(
            "Expected the recorded protein Cα selection and a step-zero frame."
        )
    ref = xyz[0]
    view, keep = _pocket(np, ref, labels, protein.heavy, ligand.heavy, bonds, fixed)
    series: dict[str, list[Data]] = {}
    max_delta = 0.0
    for i, (sample, frame) in enumerate(zip(run.samples, xyz, strict=True)):
        _distances(np, frame, protein.heavy, ligand.heavy, sample)
        moved = _fit(np, frame, ref, ca)
        if i == 0:
            moved = ref
        rmsd = _rms(np, moved[ligand.heavy] - ref[ligand.heavy])
        delta = abs(rmsd - sample.ligand_rmsd.value)
        if not math.isfinite(delta) or delta > 2e-5:
            raise ValueError(
                "Ligand pose RMSD disagrees with the saved OpenMM measurement."
            )
        max_delta = max(max_delta, delta)
        series.setdefault(sample.ensemble, []).append(
            dict(
                step=sample.step,
                time_ps=sample.time.value,
                points_nm=moved[keep],
            )
        )
    return dict(
        stages=[dict(ensemble=k, frames=v) for k, v in series.items()],
        view=view,
        seed=info["ion_seed"],
        pose=info["review"]["pose"],
        reference="Conditioning step zero"
        if "equilibration" in info
        else "Minimized startup step zero",
        ca_serials=[labels[i].serial for i in ca],
        ligand_serials=[labels[i].serial for i in ligand.heavy],
        max_saved_rmsd_difference_nm=max_delta,
        minimization=info["minimization"]["status"],
        source_sha256=sha256((run.directory / "complex.json").read_bytes()).hexdigest(),
        parent_sha256=info.get("equilibration", {}).get("parent_sha256"),
        sha256=info["sha256"],
        mdtraj=reader,
        numpy=np.__version__,
        openmm=info["versions"]["openmm"],
    )


def analyze(run: ComplexRun) -> Data:
    """Measure a startup or its first NVT + NPT continuation from its own step zero."""
    data = _aligned(run)
    count = len(data["ligand_serials"])
    reference = data["stages"][0]["frames"][0]["points_nm"][-count:]
    np = import_module("numpy")
    for stage in data["stages"]:
        frames = stage["frames"]
        for frame in frames:
            points = frame["points_nm"]
            frame["values"] = _metrics(np, points[-count:], reference)
            frame["points_nm"] = points.round(5).tolist()
        stage["means"] = {
            key: math.fsum(f["values"][key] for f in frames) / len(frames) for key in _UNITS
        }
    return dict(data, units=dict(_UNITS), method=_METHOD, limits=_LIMITS)


def _compare_phase(group: tuple[Data, ...]) -> Data:
    first = group[0]
    clock = [(f["step"], f["time_ps"]) for f in first["frames"]]
    if any(
        s["ensemble"] != first["ensemble"]
        or [(f["step"], f["time_ps"]) for f in s["frames"]] != clock
        for s in group
    ):
        raise ValueError("Ligand stability comparisons require matching phases and times.")
    metrics = {}
    for key, unit in _UNITS.items():
        means = [s["means"][key] for s in group]
        mean, sem, low, high = estimate(means)
        metrics[key] = dict(
            unit=unit,
            means=means,
            mean=mean,
            sem=sem,
            interval95=[low, high] if sem else None,
        )
    return dict(ensemble=first["ensemble"], frames=len(clock), metrics=metrics)


def compare_ligand_stability(
    *runs: ComplexRun, startups: Sequence[ComplexRun] = ()
) -> Data:
    """Compare motion about each replica's own origin, with one vote per independent run."""
    common, entries = _verified_replicas(runs, startups)
    reports = []
    for run, entry in zip(runs, entries, strict=True):
        report = run.ligand_stability()
        if report["source_sha256"] != entry["source_sha256"]:
            raise ValueError("Ligand evidence changed during comparison.")
        reports.append(report)
    protocol = dict(
        **common,
        method=_METHOD,
        units=_UNITS,
        mdtraj=reports[0]["mdtraj"],
        numpy=reports[0]["numpy"],
    )
    return dict(
        protocol=protocol,
        protocol_sha256=_fingerprint(protocol),
        replicas=entries,
        runs=reports,
        comparisons=[
            _compare_phase(group)
            for group in zip(*(r["stages"] for r in reports), strict=True)
        ],
        method="Equal mean of run means and between-run SEM per phase. Unclipped 95% Student t interval with n−1 degrees of freedom. Few runs give fragile estimates. No interval for zero observed spread.",
    )
