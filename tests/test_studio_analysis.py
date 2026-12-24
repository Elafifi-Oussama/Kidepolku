"""Small known paths for the Studio trajectory and time-series tools."""

import base64
import hashlib
import json
import math
import random
import shutil
from pathlib import Path

import pytest

from kidepolku import (
    LAMMPS,
    NVT,
    Atom,
    Box,
    K,
    LennardJones,
    Simulation,
    System,
    e,
    fs,
    g_per_mol,
    kJ_per_mol,
    nm,
    ps,
)
from kidepolku.lammps.parse import parse_dump
from kidepolku.studio._analysis import analyze
from kidepolku.studio._science import Data
from kidepolku.studio._server import Session

_FIX = Path(__file__).parent / "fixtures" / "trajectory"


def _pack(raw: bytes) -> str:
    return base64.b64encode(raw).decode()


def _frame(step: int, x: int, image: int) -> str:
    # Shuffled atom IDs. The origin is at -1 nm on x, and ID 1 crosses the face.
    return f"""ITEM: TIMESTEP
{step}
ITEM: NUMBER OF ATOMS
4
ITEM: BOX BOUNDS pp pp pp
-10 10
0 20
0 20
ITEM: ATOMS id x y z ix iy iz
2 -8 2 2 0 0 0
4 -8 2 3 0 0 0
1 {x} 2 2 {image} 0 0
3 -8 3 2 0 0 0
"""


_DUMP = _frame(10, 9, 0) + _frame(20, -9, 1) + _frame(30, -7, 1)


def _request(raw: str = _DUMP, **changes: object) -> Data:
    data: Data = dict(
        source="dump",
        metric="rmsd",
        files=[_pack(raw.encode())],
        timestep_fs=2,
        units="real",
        reference=0,
        whole=True,
        align=False,
        sites="1",
    )
    data.update(changes)
    return data


def test_crossing_and_evidence(tmp_path: Path) -> None:
    session = Session(tmp_path / "runs", None, True)
    with pytest.warns(RuntimeWarning, match="Too short"):
        r = session.dispatch("analyze", _request())
    assert r["values"] == pytest.approx([0, 0.2, 0.4]) and r["unit"] == "nm"
    assert r["times_ps"] == pytest.approx([0.02, 0.04, 0.06]) and r["reference_step"] == 10
    assert r["files_sha256"] == {
        "trajectory.dump": hashlib.sha256(_DUMP.encode()).hexdigest()
    }
    assert r["sem"] is None and r["warnings"] and r["coordinates"] == "no_jump"
    assert not session.runs and not session.root.exists()
    with pytest.warns(RuntimeWarning):
        reverse = analyze(_request(reference=2))
    assert reverse["values"] == pytest.approx([0.4, 0.2, 0])


def test_fitted_profile_with_separate_reference_atoms() -> None:
    pytest.importorskip("numpy")
    req = _request(metric="rmsf", fit="2-4", sites="1,3")
    del req["align"]
    r = analyze(req)
    assert r["atom_ids"] == [1, 3] and r["fit_ids"] == [2, 3, 4]
    assert r["values"] == pytest.approx([math.sqrt(0.08 / 3), 0], abs=1e-14)
    assert "sem" not in r and "times_ps" not in r
    with pytest.raises(ValueError, match="three"):
        analyze(dict(req, fit="2,4"))


def test_minimum_image_works_without_flags_and_cutoff_is_strict() -> None:
    rows = _DUMP.replace(" ix iy iz", "").splitlines()
    for i in range(len(rows)):
        if i % 13 >= 9:
            rows[i] = " ".join(rows[i].split()[:4])
    raw = "\n".join(rows)
    with pytest.raises(ValueError, match="ix iy iz"):
        analyze(_request(raw))
    r = analyze(
        dict(
            source="dump",
            metric="distance",
            files=[_pack(raw.encode())],
            units="real",
            timestep_fs=2,
            sites="2,1",
            cutoff_nm=0.3,
        )
    )
    assert r["values"] == pytest.approx([0.3, 0.1, 0.1])
    assert r["contacts"] == 2 and r["occupancy"] == pytest.approx(2 / 3)
    assert r["sem"] is None


@pytest.mark.parametrize(
    "change",
    [
        dict(units="metal"),
        dict(timestep_fs=0),
        dict(timestep_fs=True),
        dict(reference=-1),
        dict(reference=3),
        dict(whole=False),
        dict(align=None),
        dict(sites="1,1"),
        dict(sites="5"),
        dict(sites="1-900000000"),
        dict(sites=""),
        dict(path="other.dump"),
        dict(files=["bad?"]),
        dict(files=[]),
        dict(metric="unknown"),
        dict(files=[_pack(b"a" * (4 * 1024**2 + 1))]),
    ],
    ids=lambda x: next(iter(x)),
)
def test_refuse_ambiguous_request(change: Data) -> None:
    with pytest.raises(ValueError):
        analyze(_request(**change))


@pytest.mark.parametrize(
    ("before", "after"),
    [
        ("20\nITEM", "21\nITEM"),
        ("1 -9 2 2 1", "1 -9 2 2 0"),
        ("ix iy iz", "ix iz"),
        ("1 -9 2 2 1", "1 -1 2 2 1"),
        ("1 -9 2 2 1", "1 -9 2 2 0.5"),
        ("1 -9", "3 -9"),
        ("pp pp pp", "pp pp ff"),
    ],
)
def test_bad_flags_box_and_clock(before: str, after: str) -> None:
    assert before in _DUMP
    with pytest.raises(ValueError):
        analyze(_request(_DUMP.replace(before, after, 1)))


def test_dump_vectors_after_images(tmp_path: Path) -> None:
    lines = _frame(20, -9, 1).splitlines()
    lines[8] += " vx vy vz fx fy fz"
    for i in range(9, 13):
        lines[i] += " 1 2 3 4 5 6"
    path = tmp_path / "vectors.dump"
    path.write_text("\n".join(lines))
    (frame,) = parse_dump(path, units="real")
    assert frame.image_flags and frame.image_flags[0] == (1, 0, 0)
    assert frame.velocities and frame.velocities[0][2].to(nm / ps).value == pytest.approx(
        300
    )
    assert frame.forces and frame.forces[0][0].to(kJ_per_mol / nm).value == pytest.approx(
        4 * 41.84
    )


def _thermo(metric: str, clock: str = "timestep 2", samples: int = 3) -> Data:
    rng = random.Random(582)
    raw = f"LAMMPS\nunits real\n{clock}\nthermo_modify norm no\nStep Temp Press PotEng KinEng TotEng\n"
    raw += "".join(f"{i * 10} {85 + rng.gauss(0, 1)} 2 -5 1 -4\n" for i in range(samples))
    return dict(
        source="log", metric=metric, files=[_pack((raw + "Loop time of 1\n").encode())]
    )


@pytest.mark.parametrize(
    ("metric", "value", "unit"),
    [
        ("pressure", 0.20265, "MPa"),
        ("potential_energy", -20.92, "kJ/mol"),
        ("kinetic_energy", 4.184, "kJ/mol"),
        ("total_energy", -16.736, "kJ/mol"),
    ],
)
def test_thermo_units(metric: str, value: float, unit: str) -> None:
    r = analyze(_thermo(metric))
    assert r["values"] == pytest.approx([value] * 3)
    assert (
        r["unit"] == unit
        and r["sem"] is None
        and r["times_ps"] == pytest.approx([0, 0.02, 0.04])
    )


def test_effective_samples_and_no_silent_discard() -> None:
    r = analyze(_thermo("temperature", samples=500))
    d = r["diagnostics"]
    assert d["discarded_samples"] == 0 and len(r["values"]) == 500
    assert r["sem"] == d["reported_sem"] == d["window"]["corrected_sem_diagnostic"]
    assert 20 < d["window"]["effective_sample_size"] <= 500
    assert r["unit"] == "K"
    json.dumps(r, allow_nan=False)


@pytest.mark.parametrize(
    "clock",
    [
        "",
        "timestep 0",
        "timestep 1\ntimestep 2",
        "timestep 1\nreset_timestep 0",
        "timestep 1\nfix t all dt/reset 1 1 1 1",
    ],
)
def test_no_implicit_or_changing_clock(clock: str) -> None:
    with pytest.raises(ValueError):
        analyze(_thermo("temperature", clock))


@pytest.mark.parametrize("command", ["thermo_modify lost warn norm yes", "timestep 4"])
def test_conflicting_log_settings(command: str) -> None:
    data = _thermo("total_energy")
    raw = base64.b64decode(data["files"][0])
    data["files"] = [_pack(raw + command.encode() + b"\n")]
    with pytest.raises(ValueError, match="before the thermo table"):
        analyze(data)
    if command.startswith("thermo_modify"):
        data["files"] = [
            _pack(raw.replace(b"Step Temp", command.encode() + b"\nStep Temp"))
        ]
        with pytest.raises(ValueError, match="unambiguous"):
            analyze(data)


def test_dcd_serials_trusted_map_and_mismatch() -> None:
    pytest.importorskip("MDAnalysis")
    files = [
        _pack((_FIX / name).read_bytes())
        for name in ("sites.pdb", "crossing.dcd", "crossing.dcd.atoms.json")
    ]
    data = dict(
        files=files,
        source="dcd",
        metric="rmsd",
        trusted=True,
        whole=True,
        sites="31",
        reference=0,
        align=False,
    )
    with pytest.warns(RuntimeWarning):
        report = analyze(data)
    # Site 31 moves by (+0.2, -0.2, +0.2) nm per saved frame.
    assert report["values"] == pytest.approx([i * 0.2 * math.sqrt(3) for i in range(5)])
    assert len(report["files_sha256"]) == 3
    with pytest.raises(ValueError, match="trusted"):
        analyze(dict(data, trusted=False))
    files[-1] = _pack((_FIX / "backbone.dcd.atoms.json").read_bytes())
    with pytest.raises(ValueError, match="SHA-256"):
        analyze(data)


def test_packaged_example_and_uncertainty_decision(tmp_path: Path) -> None:
    studies = Session(tmp_path, None, True).dispatch("analysis-example", {})
    assert len(studies) == 8
    for name, r in studies.items():
        assert name == r["metric"] and r["example"]["seed"] == 42
        assert r["example"]["steps"] == 2000
        if name == "rmsf":
            assert len(r["atom_ids"]) == len(r["values"]) == 216
        else:
            assert len(r["times_ps"]) == len(r["values"]) == 201
            assert r["times_ps"][-1] == 4 and r["steps"][0] == 0
            assert r["mean"] == pytest.approx(math.fsum(r["values"]) / 201)
            assert r["sem"] == r["diagnostics"]["reported_sem"]
    assert studies["rmsd"]["diagnostics"]["drift"] and studies["rmsd"]["sem"] is None
    d = studies["distance"]
    assert d["contacts"] == sum(x < d["cutoff_nm"] for x in d["values"]) == 42
    for potential, kinetic, total in zip(
        *(
            studies[m]["values"]
            for m in ("potential_energy", "kinetic_energy", "total_energy")
        ),
        strict=True,
    ):
        assert potential + kinetic == pytest.approx(total, abs=1e-8)


@pytest.mark.skipif(shutil.which("lmp") is None, reason="Optional local lmp not installed")
def test_optional_image_flags_with_forces(tmp_path: Path) -> None:
    atom = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
    sim = Simulation(
        System.from_atoms([atom] * 27, Box.cubic(2 * nm)).on_grid((3, 3, 3)),
        NVT(85 * K),
        2 * fs,
        42,
        LennardJones(0.996 * kJ_per_mol, 0.3405 * nm, 0.85125 * nm, shift=True),
    )
    with pytest.warns(RuntimeWarning, match="Too few data"):
        run = sim.run(
            20,
            LAMMPS(
                directory=tmp_path,
                dump_every=5,
                thermo_every=1,
                block_size=2,
                image_flags=True,
                velocities=True,
                forces=True,
            ),
        )
    assert "id x y z ix iy iz vx vy vz fx fy fz" in (tmp_path / "in.lammps").read_text()
    frames = run.trajectory
    assert len(frames) == 5
    assert frames[0].image_flags == ((0, 0, 0),) * 27
    assert frames[-1].velocities and frames[-1].forces
    manifest = json.loads((tmp_path / "provenance.json").read_text())
    assert manifest["backend"]["image_flags"] is True
    with pytest.warns(RuntimeWarning, match="Too short"):
        report = analyze(_request((tmp_path / "trajectory.dump").read_text(), sites="all"))
    assert report["frames"] == 5 and report["values"][0] == 0
    assert report["steps"] == [0, 5, 10, 15, 20]
