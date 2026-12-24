"""M38. Compare the same two argon sites at step zero in three local engines."""

import argparse
import hashlib
import json
import math
import platform
import re
import shutil
import subprocess
import sys
import warnings
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from importlib import import_module
from itertools import combinations
from pathlib import Path
from typing import Any

import kidepolku as kp
from kidepolku._portable import State, initial_state

ROOT = Path(__file__).resolve().parents[2]
RADII = (0.35, 0.40)
FORCE_UNIT = kp.kJ_per_mol / kp.nm


# Energy and force bounds follow tests/test_initial_forces.py. The last two
# columns check the saved coordinates and velocities in native precision.
@dataclass(frozen=True)
class Bounds:
    """Absolute per-cell energy and per-component limits."""

    energy_kJ_mol: float
    force_kJ_mol_nm: float
    position_nm: float
    velocity_nm_ps: float


LIMITS = {
    "LAMMPS": Bounds(1e-9, 1e-9, 1e-12, 1e-12),
    "OpenMM": Bounds(1e-9, 1e-9, 1e-12, 1e-12),
    "GROMACS": Bounds(5e-6, 2e-4, 1e-6, 1e-6),
}
INPUTS = {
    "LAMMPS": ("in.lammps", "system.data"),
    "OpenMM": ("system.xml", "integrator.xml", "initial.xml"),
    "GROMACS": ("system.gro", "system.top", "run.mdp"),
}

Vectors = Sequence[Sequence[float]]


@dataclass(frozen=True)
class Reading:
    """The two ordered force vectors and potential energy of one mole of cells."""

    energy_kJ_mol: float
    forces_kJ_mol_nm: Vectors


@dataclass(frozen=True)
class Snapshot:
    """Native step-zero state converted to the common units."""

    version: str
    positions_nm: Vectors
    velocities_nm_ps: Vectors
    reading: Reading


class _Unavailable(RuntimeError):
    """The three-way comparison cannot be made in this environment."""


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _revision() -> str:
    if Path(kp.__file__).resolve().parent != ROOT / "src/kidepolku":
        raise _Unavailable("Install Kidepolku in editable mode from this checkout.")
    git = ["git", "-C", str(ROOT)]
    if subprocess.check_output(
        [*git, "status", "--porcelain", "--", "src/kidepolku", "pyproject.toml"]
    ):
        raise _Unavailable("The application source must match the recorded commit.")
    return subprocess.check_output([*git, "rev-parse", "HEAD"], text=True).strip()


def _providers() -> dict[str, str]:
    missing = [exe for exe in ("lmp", "gmx") if not shutil.which(exe)]
    if missing:
        raise _Unavailable(f"Missing local executable on PATH: {', '.join(missing)}")
    mm = import_module("openmm")
    reader = import_module("MDAnalysis")
    if not ((8, 6) <= tuple(map(int, mm.__version__.split(".")[:2])) < (9, 0)):
        raise _Unavailable("Use the existing OpenMM extra (>=8.6,<9).")
    if reader.__version__ != "2.11.0":
        raise _Unavailable("Use MDAnalysis==2.11.0 for the TRR reader.")
    if "Reference" not in {
        mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())
    }:
        raise _Unavailable("Missing the OpenMM Reference platform.")
    return {"MDAnalysis": reader.__version__, "OpenMM": mm.__version__}


def analytic(r: float) -> Reading:
    """Independent 12–6 energy and signed site forces inside the shifted cutoff."""
    if not 0 < r < 0.85125:
        raise ValueError("The pair control requires an interior distance in nm.")
    q = (0.3405 / r) ** 6
    c = (1 / 2.5) ** 6
    energy = 4 * 0.996 * (q * q - q - c * c + c)
    fx2 = 24 * 0.996 * (2 * q * q - q) / r
    return Reading(energy, ((-fx2, 0.0, 0.0), (fx2, 0.0, 0.0)))


def pair(r: float) -> kp.Simulation:
    """Construct the M38 NVE request once per separation with the public API."""
    atoms = [
        kp.Atom("Ar", (x * kp.nm, 1 * kp.nm, 1 * kp.nm), 0 * kp.e, 39.948 * kp.g_per_mol)
        for x in (0.25, 0.25 + r)
    ]
    return kp.Simulation(
        kp.System.from_atoms(atoms, kp.Box.cubic(2 * kp.nm)),
        kp.NVE(initial_temperature=85 * kp.K, shared_velocities=True),
        1 * kp.fs,
        42,
        kp.LennardJones.for_substance("argon"),
    )


def _vectors(rows: Sequence[Sequence[kp.Quantity]], unit: kp.Unit) -> list[list[float]]:
    return [[x.to(unit).value for x in row] for row in rows]


def _lammps(sim: kp.Simulation, folder: Path) -> Snapshot:
    run = sim.run(1, kp.LAMMPS(directory=folder, forces=True, velocities=True))
    frame, row = run.trajectory[0], run.thermo[0]
    if frame.step != 0 or row.step != 0 or not frame.forces or not frame.velocities:
        raise ValueError("LAMMPS requires a step-zero dump and energy.")
    lines = (folder / "in.lammps").read_text().splitlines()
    required = {
        "units real",
        "boundary p p p",
        "pair_style lj/cut 8.5125",
        "pair_modify shift yes tail no",
        "fix integrate all nve",
    }
    if (
        not required.issubset(lines)
        or [(a.to(kp.nm).value, b.to(kp.nm).value) for a, b in frame.bounds]
        != [(0.0, 2.0)] * 3
    ):
        raise ValueError("LAMMPS units, boundary, cutoff, shift or NVE mismatch.")
    return Snapshot(
        run.engine_version,
        _vectors(frame.positions, kp.nm),
        _vectors(frame.velocities, kp.nm / kp.ps),
        Reading(
            row.potential_energy.to(kp.kJ_per_mol).value, _vectors(frame.forces, FORCE_UNIT)
        ),
    )


def _openmm(sim: kp.Simulation, folder: Path) -> Snapshot:
    mm = import_module("openmm")
    sim.run(1, kp.OpenMM(directory=folder))
    state = mm.XmlSerializer.deserialize((folder / "initial.xml").read_text())
    system = mm.XmlSerializer.deserialize((folder / "system.xml").read_text())
    lj = system.getForce(0)
    u = mm.unit
    box = state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(u.nanometer)
    if (
        state.getStepCount() != 0
        or state.getTime().value_in_unit(u.picosecond) != 0
        or box.tolist() != [[2, 0, 0], [0, 2, 0], [0, 0, 2]]
        or system.getNumForces() != 1
        or lj.getNonbondedMethod() != lj.CutoffPeriodic
        or lj.getUseLongRangeCorrection()
        or lj.getUseSwitchingFunction()
        or abs(lj.getCutoffDistance().value_in_unit(u.nanometer) - 0.85125) > 1e-12
    ):
        raise ValueError("OpenMM initial state, cutoff or corrections mismatch.")
    return Snapshot(
        mm.version.full_version + " Reference",
        state.getPositions(asNumpy=True).value_in_unit(u.nanometer).tolist(),
        state.getVelocities(asNumpy=True)
        .value_in_unit(u.nanometer / u.picosecond)
        .tolist(),
        Reading(
            state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole),
            state.getForces(asNumpy=True)
            .value_in_unit(u.kilojoule_per_mole / u.nanometer)
            .tolist(),
        ),
    )


def _gromacs(sim: kp.Simulation, folder: Path) -> Snapshot:
    sample = kp.GROMACS(directory=folder).energy_forces(sim)
    lines = (folder / "run.mdp").read_text().splitlines()
    required = {
        "nsteps = 0",
        "pbc = xyz",
        "rvdw = 0.85125",
        "vdw-modifier = Potential-shift",
        "DispCorr = no",
        "tcoupl = no",
        "pcoupl = no",
    }
    if sample.atom_ids != (1, 2) or not required.issubset(lines):
        raise ValueError("GROMACS atom order, step or nonbonded protocol mismatch.")
    log = (folder / "run.log").read_text()
    version = re.search(r"(?m)^GROMACS version:\s*(\S+)", log)
    precision = re.search(r"(?m)^Precision:\s*(\S+)", log)
    if not version or not precision:
        raise ValueError("GROMACS version or precision missing.")
    # The adapter verifies GRO IDs against TRR coordinates. Independently
    # retain the actual TRR positions and velocities for the state comparison.
    trr = import_module("MDAnalysis.coordinates.TRR")
    with trr.TRRReader(str(folder / "run.trr"), convert_units=False) as reader:
        frame = reader[0]
        if (
            not frame.has_velocities
            or frame.dimensions is None
            or frame.dimensions.tolist() != [2, 2, 2, 90, 90, 90]
        ):
            raise ValueError("GROMACS initial velocities missing or cell mismatch.")
        return Snapshot(
            f"{version[1]} {precision[1]}",
            frame.positions.tolist(),
            frame.velocities.tolist(),
            Reading(
                sample.energy.to(kp.kJ_per_mol).value, _vectors(sample.forces, FORCE_UNIT)
            ),
        )


def _max_error(actual: Vectors, target: Vectors) -> float:
    if len(actual) != 2 or any(len(row) != 3 for row in actual):
        raise ValueError("Expected two ordered xyz vectors.")
    delta = [
        abs(x - y)
        for a, b in zip(actual, target, strict=True)
        for x, y in zip(a, b, strict=True)
    ]
    if not all(map(math.isfinite, delta)):
        raise ValueError("Nonfinite vector comparison.")
    return max(delta)


def differences(a: Reading, b: Reading) -> dict[str, float]:
    """Absolute whole-cell and largest Cartesian component differences."""
    energy = abs(a.energy_kJ_mol - b.energy_kJ_mol)
    if not math.isfinite(energy):
        raise ValueError("Nonfinite cell energy.")
    return {
        "energy_kJ_mol": energy,
        "force_kJ_mol_nm": _max_error(a.forces_kJ_mol_nm, b.forces_kJ_mol_nm),
    }


def validate(
    name: str, snapshot: Snapshot, state: State, reference: Reading
) -> dict[str, float]:
    """Check all six signed components, both atoms and the common step-zero state."""
    bound = LIMITS[name]
    delta = differences(snapshot.reading, reference)
    delta["position_nm"] = _max_error(snapshot.positions_nm, state.positions)
    delta["velocity_nm_ps"] = _max_error(snapshot.velocities_nm_ps, state.velocities)
    for field, tolerance in asdict(bound).items():
        if delta[field] > tolerance:
            raise ValueError(
                f"{name} {field} error {delta[field]:.9g} exceeds {tolerance}."
            )
    a, b = snapshot.reading.forces_kJ_mol_nm
    if any((a[1], a[2], b[1], b[2])) or abs(a[0] + b[0]) > bound.force_kJ_mol_nm:
        raise ValueError(f"{name} transverse force or net force check failed.")
    return delta


def _evidence(folder: Path, name: str, state: State) -> dict[str, str]:
    record = json.loads((folder / "provenance.json").read_bytes())
    # Tuples in the shared state are represented as arrays in the native records.
    inputs = json.loads(json.dumps(state.metadata["inputs"], allow_nan=False))
    lmp = name == "LAMMPS"
    engine = record["backend"]["name"] if lmp else record["engine"]
    if (
        engine != name
        or record["mode"] != "local-execution"
        or record["inputs"] != inputs
        or record["seed"] != 42
        or record["steps"] != (0 if name == "GROMACS" else 1)
        or (name == "OpenMM" and record["platform"] != "Reference")
    ):
        raise ValueError(f"{name} protocol mismatch in provenance.")
    hashes = record["files_sha256" if lmp else "sha256"]
    for filename, digest in hashes.items():
        path = folder / filename
        if (
            Path(filename).name != filename
            or path.is_symlink()
            or not path.is_file()
            or _sha(path) != digest
        ):
            raise ValueError(f"{name} artifact mismatch for {filename}.")
    # Keep volatile logs in the native inventory. Pin only replayable inputs here.
    return {f: hashes[f] for f in INPUTS[name]}


def _case(r: float, folder: Path) -> dict[str, Any]:
    sim = pair(r)
    state = initial_state(sim, 1)
    if (
        state.epsilon != 0.996
        or state.sigma != 0.3405
        or state.cutoff != 2.5 * 0.3405
        or state.mass != 39.948
        or state.box != (2, 2, 2)
        or state.positions != ((0.25, 1, 1), (0.25 + r, 1, 1))
        or state.dt != 0.001
        or sim.seed != 42
        or sim.ensemble != kp.NVE(initial_temperature=85 * kp.K, shared_velocities=True)
        or any(a.symbol != "Ar" for a in sim.system.atoms())
        or state.metadata["inputs"]["potential"]["shift"] is not True
        or state.metadata["inputs"]["potential"]["tail"] is not False
    ):
        raise ValueError("The simulation no longer matches the M38 argon protocol.")
    ref = analytic(r)
    engines = {}
    readings = {}
    for name, run in (("LAMMPS", _lammps), ("OpenMM", _openmm), ("GROMACS", _gromacs)):
        path = folder / name
        with warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always")
            snapshot = run(sim, path)
        delta = validate(name, snapshot, state, ref)
        engines[name] = dict(
            asdict(snapshot),
            max_abs_error=delta,
            inputs_sha256=_evidence(path, name, state),
            warnings=list(dict.fromkeys(str(w.message) for w in seen)),
        )
        readings[name] = snapshot.reading
    return {
        "distance_nm": r,
        "step": 0,
        "atom_ids": [1, 2],
        "inputs": state.metadata["inputs"],
        "seed": 42,
        "velocities_nm_ps": state.velocities,
        "analytic": asdict(ref),
        "engines": engines,
        "pairwise_abs": {
            f"{a} vs {b}": differences(readings[a], readings[b])
            for a, b in combinations(readings, 2)
        },
    }


def report(folder: Path) -> dict[str, Any]:
    """Return a pass only when both distances have complete, matching evidence."""
    record: dict[str, Any] = {
        "schema": "kidepolku.benchmark.m38.v1",
        "scope": "Two neutral Ar sites, step-zero cell potential and ordered forces only.",
        "runner_sha256": _sha(Path(__file__)),
        "python": platform.python_version(),
        "kidepolku": kp.__version__,
        "bounds": {name: asdict(bound) for name, bound in LIMITS.items()},
        "ledger": {
            "LAMMPS": "real. Angstrom to nm ×0.1, kcal/mol to kJ/mol ×4.184, force ×41.84, velocity ×100.",
            "OpenMM": "Reference. Positions in nm, velocities in nm/ps, energy in kJ/mol, forces in kJ/mol/nm.",
            "GROMACS": "Whole-cell XVG energy in kJ/mol. Native TRR in nm, nm/ps and kJ/mol/nm.",
            "cutoff": "Subtract LJ(rc) inside 2.5 sigma. No force shift, switching or tail correction.",
            "added_energy_per_interior_pair_kJ_mol": 4 * 0.996 * (0.4**6 - 0.4**12),
            "integration_steps": {"LAMMPS": 1, "OpenMM": 1, "GROMACS": 0},
        },
    }
    try:
        record["revision"] = _revision()
        record["providers"] = _providers()
        cases = [_case(r, folder / f"r{r:.2f}") for r in RADII]
        if record["revision"] != _revision():
            raise ValueError("Revision changed during comparison.")
        record.update(status="PASS", cases=cases)
    except (_Unavailable, ImportError, FileNotFoundError) as exc:
        record.update(status="UNVERIFIED", reason=str(exc))
    except (
        ValueError,
        RuntimeError,
        ArithmeticError,
        KeyError,
        OSError,
        subprocess.CalledProcessError,
    ) as exc:
        record.update(status="FAIL", reason=str(exc))
    return record


def main(argv: list[str] | None = None) -> int:
    """Save a comparison and the six native runs in a fresh directory."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="New local evidence directory")
    folder: Path = parser.parse_args(argv).directory
    output = folder / "report.json"
    try:
        folder.mkdir()
        data = report(folder)
        with output.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(data, f, sort_keys=True, allow_nan=False, indent=2)
            f.write("\n")
    except OSError as exc:
        print(f"Choose a new writable directory. {exc}", file=sys.stderr)
        return 2
    print(f"M38 {data['status']}  {output}  SHA-256 {_sha(output)}")
    if data["status"] != "PASS":
        print(data["reason"], file=sys.stderr)
        return 2 if data["status"] == "UNVERIFIED" else 1
    print("r (nm)  Source        Cell U (kJ/mol)   Site 2 Fx (kJ/mol/nm)")
    for case in data["cases"]:
        rows = {"Analytic": case["analytic"]}
        rows.update({k: v["reading"] for k, v in case["engines"].items()})
        for name, val in rows.items():
            print(
                f"{case['distance_nm']:.2f}    {name:10}  {val['energy_kJ_mol']:16.10f}"
                f"   {val['forces_kJ_mol_nm'][1][0]:19.10f}"
            )
    print("Step zero only. No averages or equilibration claim.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
