"""Checked complex output and per-ensemble diagnostics for exploratory trajectories."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import warnings
from collections import defaultdict
from importlib import import_module
from pathlib import Path
from typing import Any

from .complex_md import ComplexRun, ComplexSample, Data
from .diagnostics import diagnose
from .trajectory import AtomIdentity, Trajectory, TrajectoryFrame
from .units import K, Quantity, bar, kJ_per_mol, nm, ps

_REQUIRED = (
    "trajectory.dcd",
    "trajectory.dcd.atoms.json",
    "system.pdb",
    "system.xml.gz",
    "integrator.xml.gz",
    "initial.xml.gz",
    "final.xml.gz",
    "samples.csv",
    "motion.json",
)


def reopen(root: Path) -> ComplexRun:
    """Bind the time series, structure and trajectory to a trusted native run."""
    manifest = root / "complex.json"
    if manifest.is_symlink() or not manifest.is_file():
        raise ValueError("Missing or linked complex record.")
    info = json.loads(manifest.read_bytes())
    stage = info.get("equilibration")
    required: tuple[str, ...] = _REQUIRED + (
        ("system-npt.xml.gz",) if stage else ("packed.xml.gz",)
    )
    ext = info.get("extension")
    if ext:
        required = _REQUIRED + ("restart.chk", "reference.xml.gz")
        if (
            not stage
            or stage["nvt_steps"] != 0
            or stage["npt_steps"] != info["steps"]
            or info["steps"] != ext["steps"]
            or info["every"] != ext["every"]
            or ext["temperature_K"] != stage["target_K"]
            or ext["pressure_bar"] != stage["target_bar"]
            or ext["parent_sha256"] != stage["parent_sha256"]
            or ext["parent_state_sha256"] != stage["parent_state_sha256"]
            or ext["block"] < 1
            or ext["mode"] != ("state" if ext["block"] == 1 else "checkpoint")
            or ext["start_step"] < 1
            or ext["end_step"] != ext["start_step"] + info["steps"]
        ):
            raise ValueError("Unexpected NPT extension contract.")
    if "placed.sdf" in info["sha256"]:
        required += ("placed.sdf",)
    for name in required:
        path = root / name
        if not path.is_file() or path.is_symlink():
            raise ValueError(f"Missing or linked complex artifact {name}.")
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != info["sha256"].get(
                name
            ):
                raise ValueError(f"Complex hash mismatch for {name}.")
    with (root / "samples.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if (
        info["timestep_fs"] != 1
        or info["every"] <= 0
        or not 2 <= len(rows) <= 201
        or (len(rows) - (0 if ext else 1)) * info["every"] != info["steps"]
    ):
        raise ValueError("Unexpected complex sampling contract.")
    samples = []
    for i, row in enumerate(rows):
        step = ext["start_step"] + (i + 1) * info["every"] if ext else i * info["every"]
        label = "NPT" if stage and step > stage["nvt_steps"] else "NVT"
        if (
            int(row["step"]) != step
            or not math.isclose(float(row["time_ps"]), step * 0.001, abs_tol=1e-12)
            or row.get("ensemble", "NVT") != label
            or float(row["temperature_K"]) <= 0
            or int(row["contacts"]) < 0
            or (
                stage
                and (
                    len(stage["cells_nm"]) != len(rows)
                    or not math.isclose(
                        float(row["volume_nm3"]),
                        math.prod(stage["cells_nm"][i]),
                        rel_tol=1e-12,
                    )
                )
            )
        ):
            raise ValueError("Inconsistent sample clock, ensemble or measurement.")
        samples.append(
            ComplexSample(
                step,
                step * 0.001 * ps,
                float(row["temperature_K"]) * K,
                float(row["potential_kJ_mol"]) * kJ_per_mol,
                float(row["protein_rmsd_nm"]) * nm,
                float(row["ligand_rmsd_nm"]) * nm,
                float(row["closest_nm"]) * nm,
                int(row["contacts"]),
                float(row["pressure_bar"]) * bar if stage else None,
                label,
                float(row["volume_nm3"]) * nm**3 if stage else None,
            )
        )
    return ComplexRun(root, tuple(samples), info)


def checked(run: ComplexRun) -> ComplexRun:
    """Reject changes to the record as well as native files after review."""
    result = reopen(run.directory)
    if (
        result.provenance != json.loads(json.dumps(run.provenance))
        or result.samples != run.samples
    ):
        raise ValueError("Complex evidence changed after review.")
    return result


def _screen(values: list[Quantity], dt: Quantity, target: float | None = None) -> Data:
    """Describe every sample even if a stationarity test cannot be resolved."""
    v = [x.to(values[0].unit).value for x in values]
    mid = len(v) // 2
    mean = math.fsum(v) / len(v)
    summary: Data = dict(
        unit=str(values[0].unit),
        values=v,
        mean=mean,
        target=target,
        target_difference=mean - target if target is not None else None,
        first_mean=math.fsum(v[:mid]) / mid,
        second_mean=math.fsum(v[mid:]) / (len(v) - mid),
        sem=None,
        drift=None,
        diagnostics=None,
    )
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            report = diagnose(values, interval=dt)
    except ValueError as exc:
        summary["warnings"] = [str(exc)]
        return summary
    issues = list(report.warnings)
    uncertainty = report.uncertainty
    if (
        uncertainty is not None
        and target is not None
        and abs(mean - target) > 2 * uncertainty.value
    ):
        issues.append("The mean differs from the target by more than two corrected SEMs.")
    summary.update(
        sem=uncertainty.value if uncertainty is not None else None,
        drift=report.drift,
        diagnostics=report.provenance,
        warnings=issues,
    )
    return summary


def _metrics(samples: list[ComplexSample], target: float | None) -> Data:
    dt = samples[1].time - samples[0].time
    metrics = dict(
        temperature=_screen([s.temperature for s in samples], dt, 300.0),
        potential_energy=_screen([s.potential_energy for s in samples], dt),
        protein_rmsd=_screen([s.protein_rmsd for s in samples], dt),
        ligand_rmsd=_screen([s.ligand_rmsd for s in samples], dt),
    )
    pressures = [s.pressure for s in samples if s.pressure is not None]
    if pressures:
        metrics["volume"] = _screen([s.volume for s in samples if s.volume is not None], dt)
        metrics["pressure"] = _screen(
            pressures,
            dt,
            target,
        )
    return metrics


def window(blocks: tuple[ComplexRun, ...], discard: int) -> Data:
    """Check ancestry before measuring one explicitly selected NPT window."""
    samples: list[ComplexSample] = []
    sources: list[str] = []
    previous: ComplexRun | None = None
    for incoming in blocks:
        run = checked(incoming)
        spec = run.provenance.get("extension")
        if not spec:
            raise ValueError(
                "Select NPT extension blocks only. Keep the conditioning stages separate."
            )
        if previous is not None:
            parent = previous.provenance
            last = parent["extension"]
            if (
                spec["parent_sha256"] != sources[-1]
                or spec["block"] != last["block"] + 1
                or spec["parent_checkpoint_sha256"] != parent["sha256"]["restart.chk"]
                or spec["parent_state_sha256"] != parent["sha256"]["final.xml.gz"]
                or spec["start_step"] != samples[-1].step
                or spec["mode"] != "checkpoint"
                or any(
                    spec[k] != last[k]
                    for k in ("every", "temperature_K", "pressure_bar", "runtime")
                )
                or run.provenance["sha256"]["reference.xml.gz"]
                != parent["sha256"]["reference.xml.gz"]
            ):
                raise ValueError(
                    "Select consecutive blocks from one NPT trajectory in time order."
                )
        sources.append(
            hashlib.sha256((run.directory / "complex.json").read_bytes()).hexdigest()
        )
        previous = run
        samples.extend(run.samples)
    if type(discard) is not int or discard < 0 or len(samples) - discard < 2:
        raise ValueError(
            "Discard a nonnegative sample count and retain at least two observations."
        )
    retained = samples[discard:]
    return dict(
        block_sha256=sources,
        discarded_samples=discard,
        frames=len(retained),
        times_ps=[x.time.value for x in retained],
        metrics=_metrics(retained, blocks[0].provenance["extension"]["pressure_bar"]),
        limits="Consecutive blocks form one correlated trajectory. A quiet window cannot certify equilibration.",
    )


def _occupancy(
    hits: dict[tuple[int, ...], list[int]], names: dict[int, str], n: int
) -> list[Data]:
    """Count saved samples and the longest uninterrupted observed sequence."""
    rows = []
    for group, indices in hits.items():
        longest = current = 0
        previous = -2
        for i in indices:
            current = current + 1 if i == previous + 1 else 1
            longest = max(longest, current)
            previous = i
        rows.append(
            dict(
                sites=[names[k] for k in group],
                frames=indices,
                occupancy=len(indices) / n,
                longest_samples=longest,
            )
        )
    return sorted(rows, key=lambda x: (-x["occupancy"], x["sites"]))


def _hydrogens(
    np: Any, xyz: Any, donors: list[tuple[int, int]], acceptors: list[int]
) -> list[tuple[int, int, int]]:
    """Strict cross-partner N/O geometry using explicit, topologically bonded H."""
    if not donors or not acceptors:
        return []
    d, h = np.asarray(donors).T
    dist = np.linalg.norm(xyz[d, None] - xyz[None, acceptors], axis=2)
    result = []
    for i, j in zip(*np.where((dist >= 0.20) & (dist < 0.35)), strict=True):
        donor, hydrogen = donors[i]
        acceptor = acceptors[j]
        a = xyz[donor] - xyz[hydrogen]
        b = xyz[acceptor] - xyz[hydrogen]
        norm = float(np.linalg.norm(a) * np.linalg.norm(b))
        if norm == 0:
            raise ValueError("Degenerate donor–H–acceptor geometry.")
        if float(a @ b) / norm < math.cos(math.radians(150)):
            result.append((donor, hydrogen, acceptor))
    return result


def _read(run: ComplexRun) -> tuple[Any, list[AtomIdentity], list[tuple[int, int]], str]:
    """Restore continuous coordinates with the image counters and each frame's cell."""
    np = import_module("numpy")
    app = import_module("openmm.app")
    try:
        md = import_module("mdtraj")
    except ImportError as exc:
        raise RuntimeError(
            "Install kidepolku[mdtraj] to analyze the full complex trajectory."
        ) from exc
    info = run.provenance
    root = run.directory
    pdb = root / "system.pdb"
    top = app.PDBFile(str(pdb)).topology
    mapping = json.loads((root / "trajectory.dcd.atoms.json").read_bytes())
    if (
        mapping["dcd_sha256"] != info["sha256"]["trajectory.dcd"]
        or mapping["length_unit"] != "angstrom"
        or mapping["time_origin_step"] != run.samples[0].step
        or mapping["stride_steps"] != info["every"]
        or mapping["timestep_fs"] != info["timestep_fs"]
    ):
        raise ValueError("Wrong DCD map, units or clock.")
    labels = [AtomIdentity(**a) for a in mapping["atoms"]]
    if len(labels) != info["system"]["sites"] or not 1 <= len(labels) <= 35000:
        raise ValueError("Unexpected complex site count.")
    for label, site in zip(labels, top.atoms(), strict=True):
        if label != AtomIdentity(
            int(site.id),
            site.name,
            site.element.symbol,
            site.residue.chain.id,
            int(site.residue.id),
            site.residue.name,
        ):
            raise ValueError("System PDB identities differ from the writer map.")
    t = md.load_dcd(str(root / "trajectory.dcd"), top=str(pdb))
    images = np.asarray(mapping.pop("image_flags"))
    stage = info.get("equilibration")
    sides = np.asarray(stage["cells_nm"] if stage else [info["box_nm"]] * len(run.samples))
    if (
        t.xyz.shape != (len(run.samples), len(labels), 3)
        or images.shape != t.xyz.shape
        or images.dtype.kind not in "iu"
        or np.any(np.abs(images) > 100000)
        or sides.shape != (len(run.samples), 3)
        or not np.isfinite(t.xyz).all()
        or not (sides > 2).all()
        or not np.allclose(t.unitcell_angles, 90, atol=0.0001, rtol=0)
        or not np.allclose(t.unitcell_lengths, sides, atol=2e-6, rtol=0)
    ):
        raise ValueError("DCD positions, cells or image ledger differ from this run.")
    positions = t.xyz + images * sides[:, None, :]
    return (
        positions,
        labels,
        [(i.index, j.index) for i, j in top.bonds()],
        str(md.__version__),
    )


def _carry_ligand(parent: ComplexRun, out: Path) -> None:
    """Preserve the exact chemical graph across new blocks. Older blocks may lack it."""
    name = "placed.sdf"
    if name in parent.provenance["sha256"]:
        path = parent.directory / name
        raw = path.read_bytes()
        if (
            path.is_symlink()
            or hashlib.sha256(raw).hexdigest() != parent.provenance["sha256"][name]
        ):
            raise ValueError("Ligand SDF changed after review.")
        (out / name).write_bytes(raw)


def _distances(
    np: Any, xyz: Any, protein: list[int], ligand: list[int], sample: ComplexSample
) -> Any:
    """Check continuous-copy heavy distances against the native double precision record."""
    distance = np.linalg.norm(xyz[protein, None] - xyz[None, ligand], axis=2)
    if abs(float(distance.min()) - sample.closest_distance.value) > 2e-6 or not (
        np.count_nonzero(distance < 0.40 - 2e-6)
        <= sample.contacts
        <= np.count_nonzero(distance <= 0.40 + 2e-6)
    ):
        raise ValueError("Continuous DCD distances differ from the integration record.")
    return distance


def analyze(run: ComplexRun) -> Data:
    """Use one continuous protein and ligand copy. Never pool NVT with NPT."""
    np = import_module("numpy")
    run = checked(run)
    positions, labels, bonds, version = _read(run)
    info = run.provenance
    system = info["system"]
    split, offset = system["protein_sites"], system["ligand_first_index"]
    protein = [i for i in range(split) if labels[i].element != "H"]
    ligand = [i for i in range(offset, len(labels)) if labels[i].element != "H"]
    ca = [i for i in protein if labels[i].name == "CA" and labels[i].element == "C"]
    if (
        len(ca) != info["analysis"]["alpha_carbons"]
        or len(ligand) != info["analysis"]["ligand_heavy"]
        or len(protein) != info["analysis"]["protein_heavy"]
    ):
        raise ValueError("Solute heavy atom identities differ from the recorded selection.")
    names = {
        i: f"{a.chain}:{a.resname}{a.resid} {a.name} #{a.serial}"
        for i, a in enumerate(labels)
        if i < split or i >= offset
    }
    polar = {i for i in names if labels[i].element in ("N", "O")}
    pairs = [
        (i, j)
        for a, b in bonds
        for i, j in ((a, b), (b, a))
        if i in polar and j in names and labels[j].element == "H"
    ]
    p_donors = [pair for pair in pairs if pair[0] < split]
    l_donors = [pair for pair in pairs if pair[0] >= offset]
    p_acceptors = sorted(i for i in polar if i < split)
    l_acceptors = sorted(i for i in polar if i >= offset)
    stages = []
    for phase in ("NVT", "NPT"):
        indices = [i for i, s in enumerate(run.samples) if s.ensemble == phase]
        if not indices:
            continue
        if len(indices) < 2:
            raise ValueError("At least two frames are required in each ensemble.")
        samples = [run.samples[i] for i in indices]
        metrics = _metrics(
            samples, info["equilibration"]["target_bar"] if phase == "NPT" else None
        )
        contacts: dict[tuple[int, ...], list[int]] = defaultdict(list)
        geometries: dict[tuple[int, ...], list[int]] = defaultdict(list)
        ca_labels = tuple(labels[i] for i in ca)
        frames = []
        for k, index in enumerate(indices):
            xyz = positions[index]
            inside = _distances(np, xyz, protein, ligand, samples[k]) <= 0.40
            for a, b in zip(*np.nonzero(inside), strict=True):
                contacts[(protein[a], ligand[b])].append(k)
            for hit in _hydrogens(np, xyz, p_donors, l_acceptors) + _hydrogens(
                np, xyz, l_donors, p_acceptors
            ):
                geometries[hit].append(k)
            frames.append(
                TrajectoryFrame(
                    k,
                    samples[k].step,
                    samples[k].time,
                    tuple(
                        (float(x) * nm, float(y) * nm, float(z) * nm) for x, y, z in xyz[ca]
                    ),
                    atoms=ca_labels,
                )
            )
        trace = Trajectory(ca_labels, tuple(frames), info["sha256"], version)
        fit = trace.select(atom_name="CA")
        profile = trace.rmsf(fit, fit=fit)
        stages.append(
            dict(
                ensemble=phase,
                frames=len(samples),
                times_ps=[s.time.value for s in samples],
                metrics=metrics,
                pressure_available="pressure" in metrics,
                rmsf=[
                    dict(site=names[i], serial=labels[i].serial, nm=q.value)
                    for i, q in zip(ca, profile.values, strict=True)
                ],
                contacts=_occupancy(contacts, names, len(samples)),
                hydrogen_geometry=_occupancy(geometries, names, len(samples)),
            )
        )
    return dict(
        stages=stages,
        source_sha256=hashlib.sha256(
            (run.directory / "complex.json").read_bytes()
        ).hexdigest(),
        mdtraj=version,
        fit="Uniform protein Cα fit. RMSD uses time zero of the recorded clock. RMSF uses each ensemble’s first frame and temporal centroid.",
        sites="System PDB identifiers. Heavy pairs ≤0.40 nm on continuous copies. Frame indices start at zero per phase.",
        geometry="Explicit N/O–H to N/O, 0.20 ≤ D–A < 0.35 nm and D–H–A > 150°. Geometry candidates only. Acceptor chemistry unverified.",
        limits="All samples retained. Short transients cannot establish equilibrium, binding stability, affinity or lifetimes.",
    )
