"""Small read-only trajectory and thermodynamic analyses for the local Studio."""

from __future__ import annotations

import base64
import hashlib
import itertools
import math
import re
import statistics
import tempfile
from collections.abc import Sequence
from fractions import Fraction
from pathlib import Path

from .._alignment import Selection
from ..diagnostics import Diagnostics, _UnresolvedWindow, diagnose
from ..diffusion import diffusion
from ..lammps.parse import parse_dump, parse_thermo
from ..system import Box
from ..trajectory import AtomIdentity, Trajectory, TrajectoryFrame
from ..units import MPa, Quantity, fs, nm, ps
from ._pocket import inspect_pdb
from ._protein import SETTINGS, protein_report
from ._science import Data, _integer, _number
from ._structure import alpha_carbons, contact_map, hydrogen_bond, movie
from ._thermo import energy_xvg, state_data

_MAX_BYTES = 4 * 1024**2
_MAX_STEP = 2**53 - 1
_FILES = {
    "pdb": ("complex.pdb",),
    "dump": ("trajectory.dump",),
    "replicas": (),
    "log": ("log.lammps",),
    "xvg": ("energy.xvg",),
    "state": ("state.csv",),
    "dcd": ("sites.pdb", "trajectory.dcd", "trajectory.dcd.atoms.json"),
}
_THERMO = {
    "temperature": ("Temperature", "K"),
    "pressure": ("Pressure", "MPa"),
    "potential_energy": ("Potential energy", "kJ/mol"),
    "kinetic_energy": ("Kinetic energy", "kJ/mol"),
    "total_energy": ("Total energy", "kJ/mol"),
}


def _limits(atoms: int, frames: int) -> None:
    if not (1 <= atoms <= 4000 and 2 <= frames <= 2000 and atoms * frames <= 50000):
        raise ValueError(
            "Use 2–2000 frames, up to 4000 atoms and at most 50,000 atom positions."
        )


def _clock(steps: Sequence[int]) -> None:
    _limits(1, len(steps))
    if steps[-1] > _MAX_STEP or any(
        y - x != steps[1] - steps[0] for x, y in itertools.pairwise(steps)
    ):
        raise ValueError(
            "Use a regular sampling interval and steps within the exact integer range."
        )


def _relative(value: Quantity, origin: Quantity) -> Quantity:
    # Preserve decimal nm at strict contact and half-box boundaries.
    if origin.value == 0:
        return value
    return float(Fraction(str(value.value)) - Fraction(str(origin.value))) * nm


def _dump(path: Path, dt: float) -> Trajectory:
    raw = path.read_bytes()
    counts = re.findall(rb"(?m)^ITEM: NUMBER OF ATOMS[ \t]*\r?\n([^\n]+)", raw)
    if not counts or len(set(counts)) != 1 or raw.count(b"ITEM: TIMESTEP") != len(counts):
        raise ValueError("Supply a complete LAMMPS custom dump with a fixed atom count.")
    _limits(int(counts[0]), len(counts))
    frames = parse_dump(path, units="real")
    _clock([f.step for f in frames])
    # Labels stand for LAMMPS IDs only. The dump carries no chemical identity.
    atoms = tuple(
        AtomIdentity(i, "site", "X", "X", i, "SITE")
        for i in range(1, len(frames[0].positions) + 1)
    )
    (x0, x1), (y0, y1), (z0, z1) = frames[0].bounds
    cell = Box.orthorhombic(_relative(x1, x0), _relative(y1, y0), _relative(z1, z0))
    snapshots = tuple(
        TrajectoryFrame(
            i,
            f.step,
            (f.step * dt * fs).to(ps),
            tuple(
                (_relative(x, x0), _relative(y, y0), _relative(z, z0))
                for x, y, z in f.positions
            ),
            cell,
            f.image_flags,
            atoms,
        )
        for i, f in enumerate(frames)
    )
    return Trajectory(
        atoms,
        snapshots,
        {path.name: hashlib.sha256(raw).hexdigest()},
        "LAMMPS custom · units real",
    )


def _mapped(folder: Path) -> Trajectory:
    path = folder / "trajectory.dcd"
    raw = path.read_bytes()
    # Restrict native decoding to small, ordinary 32-bit record marker DCDs.
    if len(raw) < 116 or raw[4:8] != b"CORD":
        raise ValueError("Expected a complete coordinate DCD.")

    def integer(offset: int) -> int:
        return int.from_bytes(raw[offset : offset + 4], "little", signed=True)

    titles = integer(92)
    if (
        integer(0) != 84
        or integer(88) != 84
        or integer(40) != 0
        or not 4 <= titles <= 8004
        or titles != 4 + 80 * integer(96)
        or integer(96 + titles) != titles
        or integer(100 + titles) != 4
        or integer(108 + titles) != 4
    ):
        raise ValueError(
            "Use a little-endian DCD without fixed atoms and a standard header."
        )
    n, frames = integer(104 + titles), integer(8)
    _limits(n, frames)
    if len(raw) < 112 + titles + frames * (12 * n + 24):
        raise ValueError("Incomplete DCD coordinate data.")
    trace = Trajectory.open(folder / "sites.pdb", path)
    if len(trace.atoms) != n or len(trace.frames) != frames:
        raise ValueError("DCD counts differ from the header.")
    _clock([f.step for f in trace.frames])
    return trace


def _selection(trace: Trajectory, text: object) -> Selection:
    if text == "all":
        return trace.select(indices=range(len(trace.atoms)))
    if not isinstance(text, str) or len(text) > 4096:
        raise ValueError("Enter atom IDs, such as 1,3-6 or all.")
    ids = {a.serial: i for i, a in enumerate(trace.atoms)}
    indices = []
    for group in text.split(","):
        match = re.fullmatch(r"([0-9]{1,9})(?:-([0-9]{1,9}))?", group.strip())
        if not match:
            raise ValueError("Use atom IDs or PDB serials, e.g. 1,3-6 or all.")
        start = int(match[1])
        stop = int(match[2] or match[1])
        if stop < start or stop - start >= len(ids):
            raise ValueError("Check the atom ID range.")
        for serial in range(start, stop + 1):
            if serial not in ids:
                raise ValueError(f"Unknown atom ID {serial}. Check the saved IDs.")
            indices.append(ids[serial])
            if len(indices) > len(ids):
                raise ValueError("Remove duplicate atom IDs.")
    return trace.select(indices=indices)


def _series(
    values: Sequence[Quantity],
    times: Sequence[Quantity],
    steps: Sequence[int],
    *,
    discard: int = 0,
    diagnostic: tuple[Diagnostics | None, tuple[str, ...]] | None = None,
) -> Data:
    messages: Sequence[str]
    if discard < 0 or len(values) - discard < 2:
        raise ValueError("Keep at least two measurements after discarding leading samples.")
    if diagnostic is not None:
        report, messages = diagnostic
    else:
        try:
            report = diagnose(values, times=times, discard=discard)
            messages = report.warnings
        except _UnresolvedWindow as exc:
            report = None
            messages = (str(exc),)
    numbers = [v.value for v in values[discard:]]
    return dict(
        values=numbers,
        times_ps=[t.to(ps).value for t in times[discard:]],
        steps=steps[discard:],
        mean=statistics.fmean(numbers),
        warnings=messages,
        diagnostics=report.provenance if report else None,
        sem=report.uncertainty.value if report and report.uncertainty is not None else None,
    )


def _log(path: Path, metric: str, discard: int) -> Data:
    if metric not in _THERMO:
        raise ValueError("Choose temperature, pressure or a cell energy.")
    raw = path.read_bytes()
    if raw.count(b"\n") > 10000:
        raise ValueError("Select one short thermo log with at most 10,000 lines.")
    commands = [line.split() for line in raw.decode().splitlines()]
    header = next(
        (i for i, x in enumerate(commands) if x[:2] == ["Step", "Temp"]), len(commands)
    )
    clocks = [x for x in commands[:header] if x[:1] == ["timestep"]]
    if any(
        x[:1] in (["units"], ["thermo_modify"], ["timestep"]) for x in commands[header:]
    ):
        raise ValueError(
            "Provide one run with all settings declared before the thermo table."
        )
    if sum(x.count("norm") for x in commands if x[:1] == ["thermo_modify"]) != 1:
        raise ValueError("Require one unambiguous thermo_modify norm no setting.")
    if (
        len(clocks) != 1
        or len(clocks[0]) != 2
        or any(x[:1] == ["reset_timestep"] or x[3:4] == ["dt/reset"] for x in commands)
    ):
        raise ValueError(
            "Require one explicit constant timestep in fs, without clock resets."
        )
    dt = _number(float(clocks[0][1]), 1e-9, 1e6, "Timestep in fs")
    rows = parse_thermo(path)
    steps = [r.step for r in rows]
    _clock(steps)
    values = [
        r.pressure.to(MPa) if metric == "pressure" else getattr(r, metric) for r in rows
    ]
    title, unit = _THERMO[metric]
    return dict(
        title=title,
        unit=unit,
        timestep_fs=dt,
        files_sha256={path.name: hashlib.sha256(raw).hexdigest()},
        method="LAMMPS units real · thermo_modify norm no · extensive cell energies",
        **_series(values, [(s * dt * fs).to(ps) for s in steps], steps, discard=discard),
    )


def _engine_report(path: Path, metric: str, data: Data, discard: int) -> Data:
    if data["source"] == "xvg":
        if metric not in _THERMO:
            raise ValueError("Choose temperature, pressure or a cell energy.")
        steps, times, values = energy_xvg(path, metric, data)
        method = "GROMACS energy.xvg · unconstrained cell, linear COM removed · pressure converted from bar to MPa"
        settings = dict(atoms=data["atoms"], timestep_fs=data["timestep_fs"])
    else:
        steps, times, values = state_data(path, metric)
        method = "OpenMM StateDataReporter · labelled columns and recorded times in ps"
        settings = {}
    _clock(steps)
    if steps[1] <= steps[0]:
        raise ValueError("Require increasing integration steps.")
    labels = dict(_THERMO, volume=("Box volume", "nm³"), density=("Density", "g/cm³"))
    title, unit = labels[metric]
    return dict(
        title=title,
        unit=unit,
        method=method,
        **settings,
        files_sha256={path.name: hashlib.sha256(path.read_bytes()).hexdigest()},
        **_series(values, times, steps, discard=discard),
    )


def _metadata(trace: Trajectory) -> Data:
    steps = [f.step for f in trace.frames]
    return dict(
        frames=len(steps),
        atoms=len(trace.atoms),
        first_step=steps[0],
        last_step=steps[-1],
        stride=steps[1] - steps[0],
        reader=trace.reader_version,
        first_time_ps=trace.frames[0].time.to(ps).value,
        last_time_ps=trace.frames[-1].time.to(ps).value,
    )


def _rdf(trace: Trajectory, data: Data) -> Data:
    sites = _selection(trace, data["sites"])
    if data["source"] == "dump" and data["one_element"] is not True:
        raise ValueError("Confirm one element for all selected IDs. Dumps carry no labels.")
    bins = _integer(data["bins"], 2, 500, "Shell count")
    radius = _number(data["radius_nm"], 1e-9, 1e6, "Outer radius in nm")
    if len(trace.frames) * math.comb(len(sites.indices), 2) > 10_000_000:
        raise ValueError("Use fewer sites or frames for at most 10 million pair checks.")
    step = Fraction(str(radius)) / bins
    edges = [float(i * step) for i in range(bins + 1)]
    rdf = trace.rdf(sites, edges=[x * nm for x in edges])
    return dict(
        title="Radial distribution",
        unit="1",
        method="Unique minimum-image pairs · self excluded · lower edge included",
        atom_ids=[a.serial for a in sites.atoms],
        element="single element declared by user"
        if data["source"] == "dump"
        else sites.atoms[0].element,
        edges_nm=edges,
        centers_nm=[float((2 * i + 1) * step / 2) for i in range(bins)],
        values=[v.value for v in rdf.values],
        counts=rdf.counts,
        ideal=rdf.ideal,
        coordination=rdf.coordination,
        provenance=rdf.provenance,
        warnings=[
            "Descriptive pair counts. All selected pairs, including bonded pairs, contribute."
        ],
    )


def _continuous(trace: Trajectory) -> Trajectory:
    if trace.frames[0].image_flags is None:
        raise ValueError(
            "MSD and diffusion require image flags (ix iy iz or a mapped DCD)."
        )
    return trace.unwrap()


def _msd(trace: Trajectory, data: Data) -> Data:
    sites = _selection(trace, data["sites"])
    lag = _integer(data["max_lag"], 1, len(trace.frames) - 1, "Maximum lag in saved frames")
    result = _continuous(trace).msd(sites, max_lag=lag)
    return dict(
        title="Mean square displacement",
        unit="nm²",
        method=result.provenance["method"],
        atom_ids=[a.serial for a in sites.atoms],
        lag_ps=[t.value for t in result.times],
        values=[v.value for v in result.values],
        origins=result.origins,
        provenance=result.provenance,
        warnings=[
            "Drift retained. Origins overlap and fewer remain at long lags. A single path cannot supply a between-replica uncertainty."
        ],
    )


def _replicas(root: Path, names: tuple[str, ...], dt: float, data: Data) -> Data:
    if data["independent"] is not True:
        raise ValueError(
            "Confirm independently seeded runs of the same protocol and stable IDs."
        )
    seeds = data["seeds"]
    if not isinstance(seeds, list) or len(seeds) != len(names):
        raise ValueError("Provide one distinct integer seed per dump.")
    keys = [_integer(seed, 1, 900_000_000, "LAMMPS seed") for seed in seeds]
    if len(set(keys)) != len(keys):
        raise ValueError("Duplicate seeds. Use one independent path per seed.")
    reason = data["justification"]
    if not isinstance(reason, str) or not reason.strip() or len(reason) > 1000:
        raise ValueError(
            "Justify the lag window and negligible drift in 1–1000 characters."
        )
    lo = _integer(data["first_lag"], 1, 500, "First lag")
    hi = _integer(data["last_lag"], 1, 500, "Last lag")
    paths: dict[int, Trajectory] = {}
    total = 0
    for seed, name in zip(keys, names, strict=True):
        trace = _dump(root / name, dt)
        total += len(trace.atoms) * len(trace.frames)
        if total > 50000:
            raise ValueError("Use at most 50,000 atom positions across all replicas.")
        paths[seed] = _continuous(trace)
    first = paths[keys[0]]
    sites = _selection(first, data["sites"])
    result = diffusion(
        paths, sites, fit_lags=(lo, hi), drift="retain", justification=reason.strip()
    )
    warnings = [
        "Conditional on the chosen lag range, independence and negligible drift. Thermostat and finite-size effects are uncorrected."
    ]
    if len(paths) < 5:
        warnings.append("Few replicas make this interval fragile.")
    if result.interval95[0].value <= 0:
        warnings.append("The interval includes zero. A positive coefficient is unresolved.")
    return dict(
        **_metadata(first),
        files_sha256={
            k: v for path in paths.values() for k, v in path.files_sha256.items()
        },
        title="Self-diffusion",
        method=result.provenance["method"],
        atom_ids=[a.serial for a in sites.atoms],
        unit="nm²",
        lag_ps=[t.value for t in result.times],
        values=[v.value for v in result.msd],
        origins=[len(first.frames) - i for i in range(hi + 1)],
        estimate=dict(
            unit="nm²/ps",
            mean=result.mean.value,
            sem=result.sem.value,
            interval95=[x.value for x in result.interval95],
            log_slope=result.exponent,
            fit_lags=[lo, hi],
            intercept_nm2=result.provenance["intercept_nm2"],
            paths=[
                dict(seed=seed, file=name, value=v.value)
                for seed, name, v in zip(keys, names, result.estimates, strict=True)
            ],
        ),
        independent_same_protocol_declared=True,
        provenance=result.provenance,
        warnings=warnings,
    )


def _trajectory(trace: Trajectory, data: Data) -> Data:
    metric = data["metric"]
    steps = [f.step for f in trace.frames]
    common = _metadata(trace)
    common.update(unit="nm", files_sha256=dict(trace.files_sha256))
    if metric in SETTINGS:
        return common | protein_report(trace, data)
    if metric == "contact_map":
        return common | contact_map(trace, data)
    if metric == "hbonds":
        return common | hydrogen_bond(trace, _selection(trace, data["sites"]), data)
    if metric in ("viewer", "gyration"):
        sites = (
            alpha_carbons(trace)
            if data["sites"] == "CA" and data["source"] == "dcd"
            else _selection(trace, data["sites"])
        )
        if metric == "viewer":
            return common | movie(trace, sites, data)
        if trace.frames[0].image_flags is not None:
            trace = trace.unwrap()
        size = trace.gyration(sites, whole=data["whole"])
        return dict(
            **common,
            title="Radius of gyration",
            method="Mass-weighted about the instantaneous center of mass",
            atom_ids=[a.serial for a in sites.atoms],
            provenance=size.provenance,
            **_series(
                size.values, size.times, steps, diagnostic=(size.summary, size.warnings)
            ),
        )
    if metric == "rdf":
        return common | _rdf(trace, data)
    if metric == "msd":
        return common | _msd(trace, data)
    if metric == "distance":
        pair = _selection(trace, data["sites"])
        if len(pair.indices) != 2:
            raise ValueError("Choose exactly two distinct atom IDs.")
        i, j = pair.indices
        cutoff = _number(data["cutoff_nm"], 1e-9, 1e6, "Contact cutoff in nm")
        contacts = trace.contacts(
            trace.select(indices=[i]),
            trace.select(indices=[j]),
            cutoff=cutoff * nm,
            exclude_same_residue=False,
        )
        return dict(
            **common,
            title="Pair distance",
            method="Minimum image before alignment · strict distance < cutoff",
            atom_ids=[a.serial for a in pair.atoms],
            contacts=contacts.counts[0],
            occupancy=contacts.occupancy[0],
            cutoff_nm=cutoff,
            **_series(contacts.distances[0], contacts.times, steps),
        )
    if data["whole"] is not True:
        raise ValueError(
            "Confirm that the selected sites start whole and their images are trustworthy."
        )
    if trace.frames[0].image_flags is not None:
        trace = trace.unwrap()
    elif data["source"] == "dump":
        raise ValueError(
            "RMSD and RMSF need ix iy iz in the LAMMPS dump. Use image_flags=True or measure distance."
        )
    reference = _integer(data["reference"], 0, len(steps) - 1, "Reference frame")
    sites = _selection(trace, data["sites"])
    common.update(
        reference=reference,
        reference_step=steps[reference],
        atom_ids=[a.serial for a in sites.atoms],
        coordinates="no_jump"
        if "no_jump" in trace.transforms
        else "user-confirmed continuous DCD",
    )
    if metric == "rmsd":
        series = trace.rmsd(sites, align=data["align"], reference=reference)
        return dict(
            **common,
            title="RMSD",
            align=series.align,
            numpy_version=series.alignments[-1].numpy_version if series.align else None,
            method="Uniform Kabsch on selected sites"
            if series.align
            else "Cartesian, no fit",
            **_series(
                series.values,
                series.times,
                steps,
                diagnostic=(series.summary, series.warnings),
            ),
        )
    fit = _selection(trace, data["fit"])
    profile = trace.rmsf(sites, fit=fit, reference=reference)
    return dict(
        **common,
        title="RMSF",
        numpy_version=profile.provenance["numpy"],
        method="Uniform Kabsch · per-site temporal mean · denominator N",
        fit_ids=[a.serial for a in fit.atoms],
        values=[x.to(nm).value for x in profile.values],
        warnings=[
            "Per-site fluctuations are descriptive. No independence or sampling uncertainty is inferred."
        ],
    )


def analyze(data: Data) -> Data:
    """Parse only bounded, explicitly supplied bytes. No client path is opened."""
    source, metric = data.get("source"), data.get("metric")
    if not isinstance(source, str) or source not in _FILES or not isinstance(metric, str):
        raise ValueError("Choose a supported analysis and file type.")
    fields = {"source", "metric", "files"}
    if source == "dcd":
        fields.add("trusted")
        if data.get("trusted") is not True:
            raise ValueError(
                "Only use a trusted DCD, labelled PDB and original writer's atom map."
            )
    names = _FILES[source]
    files = data.get("files")
    if source == "replicas":
        if (
            metric != "diffusion"
            or not isinstance(files, list)
            or not 2 <= len(files) <= 32
        ):
            raise ValueError("For diffusion select 2–32 independently seeded LAMMPS dumps.")
        fields.update(
            ("sites", "seeds", "independent", "first_lag", "last_lag", "justification")
        )
        names = tuple(f"path-{i + 1}.dump" for i in range(len(files)))
    elif source == "pdb":
        if metric == "pocket":
            fields.update(("ligand", "altloc"))
        elif metric != "ligands":
            raise ValueError("Choose ligand options or a binding pocket.")
    elif source == "dcd" and metric in SETTINGS:
        fields.update(("whole", *SETTINGS[metric]))
    elif source == "dcd" and metric in ("contact_map", "gyration", "hbonds"):
        fields.update(
            {
                "contact_map": ("cutoff_nm",),
                "gyration": ("sites", "whole"),
                "hbonds": ("sites", "angle_deg", "cutoff_nm"),
            }[metric]
        )
    elif source == "xvg":
        fields.update(("timestep_fs", "atoms"))
    elif source not in ("log", "state"):
        fields.add("sites")
        if metric == "viewer":
            fields.add("coordinates")
        elif metric == "distance":
            fields.add("cutoff_nm")
        elif metric == "rdf":
            fields.update(("radius_nm", "bins"))
            if source == "dump":
                fields.add("one_element")
        elif metric == "msd":
            fields.add("max_lag")
        elif metric in ("rmsd", "rmsf"):
            fields.update(("reference", "whole", "align" if metric == "rmsd" else "fit"))
        else:
            raise ValueError("Choose an observable supported by this trajectory format.")
    if source in ("dump", "replicas"):
        fields.update(("units", "timestep_fs"))
        if data.get("units") != "real":
            raise ValueError("Confirm LAMMPS units real. Dumps carry no unit style.")
    thermal = source in ("log", "xvg", "state")
    if thermal and "discard" in data:
        fields.add("discard")
    if set(data) != fields or not isinstance(files, list) or len(files) != len(names):
        raise ValueError("Supply the required files and explicit analysis settings.")
    with tempfile.TemporaryDirectory(prefix="kidepolku-analysis-") as directory:
        root = Path(directory)
        size = 0
        for filename, content in zip(names, files, strict=True):
            if not isinstance(content, str) or len(content) > 6 * 1024**2:
                raise ValueError("Supply small base64 data files.")
            raw = base64.b64decode(content, validate=True)
            size += len(raw)
            if not raw or size > _MAX_BYTES:
                raise ValueError("Select nonempty files up to 4 MiB combined.")
            (root / filename).write_bytes(raw)
        if source == "pdb":
            return inspect_pdb((root / "complex.pdb").read_bytes(), data)
        result: Data = {
            "format": "kidepolku.analysis.v1",
            "source": source,
            "metric": metric,
        }
        if thermal:
            discard = _integer(
                data.get("discard", 0), 0, 1998, "Leading samples to discard"
            )
            if source == "log":
                result.update(_log(root / names[0], metric, discard))
            else:
                result.update(_engine_report(root / names[0], metric, data, discard))
            result.update(
                discarded_samples=discard, input_samples=len(result["values"]) + discard
            )
        else:
            if source in ("dump", "replicas"):
                dt = _number(data["timestep_fs"], 1e-9, 1e6, "Timestep in fs")
                result.update(
                    timestep_fs=dt, input_units="real", clock="step × declared timestep"
                )
                if source == "replicas":
                    result.update(_replicas(root, names, dt, data))
                    return result
                trace = _dump(root / "trajectory.dump", dt)
            else:
                trace = _mapped(root)
            result.update(_trajectory(trace, data))
        return result
