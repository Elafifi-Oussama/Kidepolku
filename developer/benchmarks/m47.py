"""Generate one offline M47 RMSD evidence record from the frozen synthetic fixture."""

import argparse
import hashlib
import json
import math
import platform
import subprocess
import sys
import warnings
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from types import ModuleType
from typing import Any

import kidepolku as kp

ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT / "tests/fixtures/trajectory"
INPUTS = {
    "backbone.pdb": "0473bb102a9d68ae6876da7495a4b46c9aab147fd3ba6ee7a469de4b60aeffa3",
    "backbone.dcd": "e0186f6ac8e736d6bfc8eb5d06ae0d6b18cc7ec83ae1277a40105bff98041479",
    "backbone.dcd.atoms.json": "9dc7de5325de43dbe77ba3b9d2228aca666b71711d831624011b98be0f04b3e9",
}
# Independent integer sums over all sites and axes from tests/test_rmsd.py.
SUMS_A2 = (0, 0, 818, 25, 488)
TIMES_PS = [i * 0.01 for i in range(5)]
INDICES = list(range(12))
LIMITS = {
    "raw_analytic_max_nm": 1e-14,
    "rigid_fit_below_nm": 1e-12,
    "mirror_above_nm": 0.05,
    "independent_below_nm": 1e-6,
    "rotation_max_abs_error": 1e-12,
}


class _Unverified(RuntimeError):
    """A prerequisite is unavailable, so no successful result can be claimed."""


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _revision() -> str:
    if Path(kp.__file__).resolve().parent != ROOT / "src/kidepolku":
        raise _Unverified("Use the checkout's editable Kidepolku install.")
    git = ["git", "-C", str(ROOT)]
    dirty = subprocess.check_output(
        [*git, "status", "--porcelain", "--", "src/kidepolku", "pyproject.toml"]
    )
    if dirty:
        raise _Unverified("Commit or isolate local application changes before measuring.")
    return subprocess.check_output([*git, "rev-parse", "HEAD"], text=True).strip()


def _provider(name: str, expected: str) -> ModuleType:
    try:
        provider = import_module(name)
    except ImportError as exc:
        raise _Unverified(f"Cannot import {name}. Requires {name}=={expected}.") from exc
    if provider.__version__ != expected:
        raise _Unverified(
            f"Found {name} {provider.__version__}. Requires {name}=={expected}."
        )
    return provider


def reject_swapped_map(folder: Path) -> None:
    """Require the actual importer to reject a disposable, reordered sidecar."""
    with TemporaryDirectory() as tmp:
        dcd = Path(tmp) / "backbone.dcd"
        dcd.write_bytes((folder / dcd.name).read_bytes())
        sidecar = dcd.with_suffix(".dcd.atoms.json")
        mapping = json.loads((folder / sidecar.name).read_bytes())
        atoms = mapping["atoms"]
        atoms[0], atoms[1] = atoms[1], atoms[0]
        sidecar.write_text(json.dumps(mapping), encoding="utf-8")
        try:
            kp.Trajectory.open(folder / "backbone.pdb", dcd)
        except ValueError as exc:
            if "atom order" in str(exc):
                return
            raise
        raise ValueError("The reader accepted the swapped atom map.")


def _comparison(values: list[float], reference: list[float]) -> dict[str, float | int]:
    errors = [abs(x - y) for x, y in zip(values, reference, strict=True)]
    if not all(math.isfinite(e) for e in errors):
        raise ValueError("Nonfinite RMSD comparison.")
    worst = max(errors)
    return {"max_abs_nm": worst, "frame": errors.index(worst)}


def _reference_coordinates(md: ModuleType, trace: kp.Trajectory) -> Any:
    other = md.load_dcd(str(FIXTURE / "backbone.dcd"), top=str(FIXTURE / "backbone.pdb"))
    labels = [
        (
            a.serial,
            a.name,
            a.element.symbol,
            a.residue.chain.chain_id,
            a.residue.resSeq,
            a.residue.name,
        )
        for a in other.topology.atoms
    ]
    expected = [
        (a.serial, a.name, a.element, a.chain, a.resid, a.resname) for a in trace.atoms
    ]
    if labels != expected or other.xyz.shape != (5, 12, 3):
        raise ValueError("MDTraj atom identity, order or frame shape mismatch.")
    # All images in this frozen fixture are zero. MDTraj already returns nm.
    return other.xyz


def _series(trace: kp.Trajectory, xyz: Any, align: bool) -> dict[str, Any]:
    rms = import_module("MDAnalysis.analysis.rms")
    series = trace.rmsd(trace.select(indices=INDICES), reference=0, align=align)
    if (
        series.reference_frame != 0
        or series.align is not align
        or list(series.selection.indices) != INDICES
        or series.transforms != (("no_jump", "align") if align else ("no_jump",))
        or series.files_sha256 != INPUTS
    ):
        raise ValueError("RMSD provenance differs from the M47 protocol.")
    if list(series.times) != [t * kp.ps for t in TIMES_PS] or any(
        q.unit != kp.nm for q in series.values
    ):
        raise ValueError("Unexpected sample times or RMSD units.")
    if series.summary is not None or not any("Too short" in w for w in series.warnings):
        raise ValueError("Five frames require a short-series warning and no SEM.")
    values = [q.value for q in series.values]
    reference = [float(rms.rmsd(frame, xyz[0], superposition=align)) for frame in xyz]
    comparison = _comparison(values, reference)
    if comparison["max_abs_nm"] >= LIMITS["independent_below_nm"]:
        raise ValueError(
            f"Independent comparison failed for align={align} at "
            f"frame {comparison['frame']} with error {comparison['max_abs_nm']} nm."
        )
    if values[:2] != [0.0, 0.0] or min(values) < 0:
        raise ValueError("Reference and duplicate must be zero. RMSD must be nonnegative.")
    result: dict[str, Any] = {
        "values_nm": values,
        "reference_nm": reference,
        "comparison": comparison,
        "provenance": series.provenance,
    }
    if align:
        np = import_module("numpy")
        (fit,) = series.alignments
        determinants = [float(np.linalg.det(t.rotation)) for t in fit.transforms]
        if len(determinants) != 5 or not all(
            abs(d - 1.0) <= LIMITS["rotation_max_abs_error"] for d in determinants
        ):
            raise ValueError("Fitted transforms must all be proper rotations.")
        result["rotation_determinants"] = determinants
        if (
            values[2] >= LIMITS["rigid_fit_below_nm"]
            or values[4] <= LIMITS["mirror_above_nm"]
        ):
            raise ValueError("Rigid transform or mirror control failed.")
    else:
        expected = [math.sqrt(total / 12) / 10 for total in SUMS_A2]
        analytic = _comparison(values, expected)
        if analytic["max_abs_nm"] > LIMITS["raw_analytic_max_nm"]:
            raise ValueError(f"Raw analytic RMSD failed at frame {analytic['frame']}.")
        result["analytic_nm"] = expected
        result["analytic_comparison"] = analytic
    return result


def _measure(md: ModuleType) -> dict[str, Any]:
    reject_swapped_map(FIXTURE)
    trace = kp.Trajectory.open(FIXTURE / "backbone.pdb", FIXTURE / "backbone.dcd").unwrap()
    if trace.files_sha256 != INPUTS or trace.frame_indices != tuple(range(5)):
        raise ValueError("Unexpected trajectory source or frame order.")
    xyz = _reference_coordinates(md, trace)
    raw = _series(trace, xyz, False)
    fitted = _series(trace, xyz, True)
    if not 0 < fitted["values_nm"][3] < raw["values_nm"][3]:
        raise ValueError("The displaced oxygen must retain a nonzero, reduced deviation.")
    return {
        "swapped_map": "rejected",
        "times_ps": [f.time.to(kp.ps).value for f in trace.frames],
        "raw": raw,
        "fitted": fitted,
    }


def report() -> dict[str, Any]:
    """Collect a complete pass or a non-success record without partial measurements."""
    record: dict[str, Any] = {
        "schema": "kidepolku.benchmark.m47.v1",
        "scope": "Synthetic ALA-GLY-ALA geometry only. No equilibrium or stability claim.",
        "frames": ["reference", "duplicate", "rigid motion", "oxygen displaced", "mirror"],
        "raw_sums_squared_angstrom": SUMS_A2,
        "runner_sha256": _sha(Path(__file__)),
        "reference": "MDTraj coordinates in nm and MDAnalysis RMSD (QCP when fitted)",
        "limits": LIMITS,
        "versions": {"python": platform.python_version(), "kidepolku": kp.__version__},
    }
    try:
        record["revision"] = _revision()
        hashes = {name: _sha(FIXTURE / name) for name in INPUTS}
        record["inputs_sha256"] = hashes
        for name, digest in hashes.items():
            if digest != INPUTS[name]:
                raise ValueError(f"Untrusted input SHA-256 for {name}.")
        mda = _provider("MDAnalysis", "2.11.0")
        md = _provider("mdtraj", "1.11.2")
        record["versions"].update(
            MDAnalysis=mda.__version__,
            mdtraj=md.__version__,
            numpy=import_module("numpy").__version__,
        )
        with warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always")
            measured = _measure(md)
        if record["revision"] != _revision() or any(
            _sha(FIXTURE / name) != digest for name, digest in hashes.items()
        ):
            raise ValueError("Revision or inputs changed during measurement.")
        record.update(
            measured,
            status="PASS",
            warnings=list(dict.fromkeys(str(w.message) for w in seen)),
        )
    except OSError as exc:
        record.update(
            status="UNVERIFIED",
            reason=f"Cannot access {Path(exc.filename).name if exc.filename else 'input'} ({exc.strerror}).",
        )
    except (_Unverified, ImportError, subprocess.CalledProcessError) as exc:
        record.update(status="UNVERIFIED", reason=str(exc))
    except (ValueError, RuntimeError, ArithmeticError) as exc:
        record.update(status="FAIL", reason=str(exc))
    return record


def main(argv: list[str] | None = None) -> int:
    """Write a new JSON file, keeping native reader output off the data path."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report file")
    output: Path = parser.parse_args(argv).output
    if output.exists():
        print("Choose a new report filename.", file=sys.stderr)
        return 2
    data = report()
    payload = json.dumps(data, sort_keys=True, allow_nan=False, indent=2) + "\n"
    try:
        with output.open("xb") as stream:
            stream.write(payload.encode("utf-8"))
    except OSError as exc:
        print(f"Cannot save evidence — {exc}", file=sys.stderr)
        return 2
    print(f"M47 {data['status']}  {output}  SHA-256 {_sha(output)}")
    if data["status"] != "PASS":
        print(data["reason"], file=sys.stderr)
        return 1 if data["status"] == "FAIL" else 2
    print("Frame   Time (ps)        Raw (nm)    Fitted (nm)   Control")
    for i, t in enumerate(data["times_ps"]):
        print(
            f"{i:5}   {t:9.2f}  {data['raw']['values_nm'][i]:14.7g}"
            f" {data['fitted']['values_nm'][i]:14.7g}   {data['frames'][i]}"
        )
    print(
        f"Raw analytic maximum error {data['raw']['analytic_comparison']['max_abs_nm']:.4g} nm"
    )
    for key in ("raw", "fitted"):
        error = data[key]["comparison"]
        print(
            f"{key} maximum difference {error['max_abs_nm']:.4g} nm at frame {error['frame']}"
        )
    print(data["raw"]["provenance"]["warnings"][0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
