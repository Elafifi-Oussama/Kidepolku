"""Solvation of reviewed chains, restrained warmup, handoff and Studio consent."""

import base64
import csv
import json
import random
import shutil
import struct
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest

from kidepolku import (
    K,
    OpenMM,
    PreparedProtein,
    ProteinPreparation,
    ProteinRun,
    ProteinWaterPlan,
    e,
    fs,
    kJ_per_mol,
    mol_per_liter,
    nm,
)
from kidepolku.bio.complex import brd4_source
from kidepolku.studio._server import Session


def fragment() -> bytes:
    # Treat four residues from the included example as a free-terminus test peptide.
    return (
        b"\n".join(
            line
            for line in brd4_source().splitlines()
            if line.startswith(b"ATOM  ") and 42 <= int(line[22:26]) <= 45
        )
        + b"\nEND\n"
    )


@pytest.fixture(scope="module")
def prepared() -> PreparedProtein:
    pytest.importorskip("openmm")
    pytest.importorskip("pdbfixer")
    return ProteinPreparation.from_bytes(fragment()).prepare(
        pH=7, seed=42, reviewed=True, rebuild_missing=True
    )


@pytest.fixture(scope="module")
def solvated(prepared: PreparedProtein) -> ProteinWaterPlan:
    before = random.getstate()
    plan = prepared.in_water(
        seed=84,
        nvt_steps=5,
        npt_steps=25,
        salt=0 * mol_per_liter,
        ca_restraint=500 * kJ_per_mol / nm**2,
    )
    assert random.getstate() == before
    return plan


@pytest.mark.parametrize(
    "changes",
    [
        dict(seed=True),
        dict(seed=2147483646),
        dict(nvt_steps=0),
        dict(npt_steps=26),
        dict(npt_steps=1005),
        dict(temperature=300),
        dict(temperature=20 * K),
        dict(pressure=1 * K),
        dict(timestep=1.2 * fs),
        dict(padding=0.1 * nm),
        dict(salt=0.6 * mol_per_liter),
        dict(ca_restraint=0 * kJ_per_mol / nm**2),
        dict(ca_restraint=100 * K),
    ],
)
def test_preflight_before_packing(
    prepared: PreparedProtein, changes: dict[str, Any]
) -> None:
    settings: dict[str, Any] = dict(seed=84, nvt_steps=5, npt_steps=25)
    with (
        patch("kidepolku.protein_water.import_module") as loader,
        pytest.raises(ValueError),
    ):
        prepared.in_water(**(settings | changes))
    loader.assert_not_called()


def test_preparation_integrity(prepared: PreparedProtein) -> None:
    for wrong in (
        replace(prepared, pdb=prepared.pdb + b" "),
        replace(prepared, charge=prepared.charge + 1 * e),
        replace(prepared, bonds=prepared.bonds[:-1]),
        replace(prepared, provenance=dict(prepared.provenance, pH=6)),
    ):
        with pytest.raises(ValueError, match="changed"):
            wrong.in_water(seed=5, nvt_steps=10, npt_steps=25)


def test_native_water_review(
    prepared: PreparedProtein, solvated: ProteinWaterPlan, tmp_path: Path
) -> None:
    r = solvated.review
    assert r["prepared_sha256"] == sha256(prepared.pdb).hexdigest()
    assert r["protein_atoms"] == prepared.provenance["atoms"]
    assert r["residues"] == len(r["ca_indices"]) == 4
    assert abs(r["net_charge_e"]) < 1e-6
    assert r["sodium_ions"] == r["chloride_ions"] == 0 and r["waters"] > 0
    assert r["total_atoms"] == r["protein_atoms"] + 3 * r["waters"]
    r["seed"] = 77
    assert solvated.review["seed"] == 84
    backend = OpenMM(directory=tmp_path / "forbidden")
    with pytest.raises(ValueError, match="reviewed"):
        solvated.run(backend=backend)
    with pytest.raises(ValueError, match="requires OpenMM"):
        solvated.run(backend=object(), reviewed=True)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="changed"):
        replace(solvated, _system_xml="wrong").run(backend=backend, reviewed=True)
    with pytest.raises(ValueError, match="protocol changed"):
        replace(solvated, _review=json.dumps(r)).run(backend=backend, reviewed=True)
    assert not list(tmp_path.iterdir())


def test_real_approved_npt(solvated: ProteinWaterPlan, tmp_path: Path) -> None:
    mm = pytest.importorskip("openmm")
    np = pytest.importorskip("numpy")
    u = mm.unit
    with pytest.warns(RuntimeWarning, match="unavailable"):
        result = solvated.run(backend=OpenMM(directory=tmp_path), reviewed=True)
    read = result.measurements
    assert read["steps"] == [10, 15, 20, 25, 30]
    assert read["times_ps"] == pytest.approx([0.02, 0.03, 0.04, 0.05, 0.06])
    assert len(result.thermo) == 5
    assert all(r.uncertainty is None for r in result.results)
    assert read["metrics"]["ca_rmsd"]["unit"] == "nm"
    assert read["metrics"]["pressure"]["target"] == 1
    assert result.minimization.cap == 100
    with (tmp_path / "npt.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert result.temperature.value.to(K).value == pytest.approx(
        sum(float(r["K"]) for r in rows) / 5
    )
    provenance = json.loads((tmp_path / "provenance.json").read_bytes())
    for name, digest in provenance["sha256"].items():
        assert sha256((tmp_path / name).read_bytes()).hexdigest() == digest
    for filename, key in (
        ("protein.pdb", "prepared"),
        ("solvated.pdb", "solvated"),
        ("preparation.json", "preparation"),
        ("system.xml", "system"),
    ):
        assert provenance["sha256"][filename] == solvated.review[key + "_sha256"]

    def xml(name: str) -> Any:
        return mm.XmlSerializer.deserialize((tmp_path / (name + ".xml")).read_text())

    def positions(name: str) -> Any:
        return xml(name).getPositions(asNumpy=True).value_in_unit(u.nanometer)

    anchors = solvated.review["ca_indices"]
    delta = (positions("after-nvt") - positions("initial"))[anchors]
    side = solvated.review["side_nm"]
    delta -= side * np.rint(delta / side)
    energy = 250 * np.sum(delta * delta)
    assert energy > 0 and read["nvt_final_restraint_kJ_mol"] == pytest.approx(
        energy, abs=1e-8
    )
    for name, strength in [("nvt", 500), ("npt", 0)]:
        system = xml(name)
        (bias,) = (f for f in system.getForces() if f.getForceGroup() == 31)
        assert [
            bias.getParticleParameters(i)[0] for i in range(bias.getNumParticles())
        ] == anchors
        assert bias.getGlobalParameterDefaultValue(0) == strength
    assert xml("final").getParameters()["k_ca"] == 0
    volume = xml("final").getPeriodicBoxVolume().value_in_unit(u.nanometer**3)
    mass = sum(
        system.getParticleMass(i).value_in_unit(u.dalton)
        for i in range(system.getNumParticles())
    )
    assert read["metrics"]["density"]["values"][-1] == pytest.approx(
        mass / (volume * 0.602214076)
    )


def test_studio_one_use_review(tmp_path: Path) -> None:
    pytest.importorskip("openmm")
    pytest.importorskip("pdbfixer")
    session = Session(tmp_path, None, True)
    fields = dict(
        source="pdb", file=base64.b64encode(fragment()).decode(), pH=7, seed=42, altloc=None
    )
    try:
        with session.dock_lock:
            options = session.dispatch(
                "prepare-protein", dict(source="pdb", file=fields["file"], action="options")
            )
            assert not options["labels"]
            inspection = session.dispatch("prepare-protein", dict(fields, action="review"))
            with pytest.raises(ValueError, match="active"):
                session.dispatch("prepare-protein", dict(fields, action="build"))
        model = session.dispatch(
            "prepare-protein",
            dict(
                fields,
                action="build",
                review_id=inspection["review_id"],
                reviewed=True,
                rebuild_missing=True,
            ),
        )
        spec = dict(
            action="review",
            model=model["model"],
            seed=84,
            nvt_steps=5,
            npt_steps=25,
            temperature=300,
            pressure=1,
            timestep=1,
            padding=1,
            salt=0,
            spring=None,
        )
        for delta in (
            dict(directory="outside"),
            dict(model="not-a-key"),
            dict(temperature=True),
            dict(spring=0),
        ):
            with pytest.raises(ValueError):
                session.dispatch("protein-water", spec | delta)
        review = session.dispatch("protein-water", spec)
        assert review["review"]["ca_spring_kJ_mol_nm2"] is None
        assert review["review"]["prepared_sha256"] == model["provenance"]["output_sha256"]
        job = dict(action="run", review_id=review["review_id"], reviewed=True)
        for delta in (
            dict(reviewed=1),
            dict(review_id="wrong"),
            dict(directory="/tmp"),
            dict(seed=44),
        ):
            with pytest.raises(ValueError):
                session.dispatch("protein-water", job | delta)
        with pytest.warns(RuntimeWarning, match="unavailable"):
            done = session.dispatch("protein-water", job)
        assert done["measurements"]["nvt_final_restraint_kJ_mol"] is None
        assert (tmp_path / done["folder"] / "npt.dcd").is_file()
        with pytest.raises(ValueError, match="confirm"):
            session.dispatch("protein-water", job)
        key = done["key"]
        assert (
            session.dispatch("protein-water", {"action": "recent"})["runs"][0]["key"] == key
        )
        assert (
            session.dispatch("protein-water", dict(action="inspect", key=key))["record"]
            == done["record"]
        )
        request = dict(action="review-extension", key=key, steps=25)
        for delta in (
            dict(key="unknown"),
            dict(directory="/tmp"),
            dict(seed=21),
            dict(steps=1),
        ):
            with pytest.raises(ValueError):
                session.dispatch("protein-water", request | delta)
        approval = session.dispatch("protein-water", request)
        assert approval["plan"]["start_step"] == 30
        continuation = dict(action="extend", reviewed=True, review_id=approval["review_id"])
        for delta in (
            dict(steps=50),
            dict(reviewed=1),
            dict(review_id="old"),
            dict(key=key),
        ):
            with pytest.raises(ValueError, match="confirm"):
                session.dispatch("protein-water", continuation | delta)
        with pytest.warns(RuntimeWarning, match="unavailable"):
            following = session.dispatch("protein-water", continuation)
        assert following["measurements"]["steps"] == [35, 40, 45, 50, 55]
        assert following["folder"] != done["folder"]
        with pytest.raises(ValueError, match="confirm"):
            session.dispatch("protein-water", continuation)
    finally:
        session.pool.shutdown()


def test_periodic_ca_force_and_release() -> None:
    mm = pytest.importorskip("openmm")
    from kidepolku._protein_measure import ca_springs

    u = mm.unit
    system = mm.System()
    system.addParticle(12)
    system.addParticle(12)
    system.setDefaultPeriodicBoxVectors((3, 0, 0), (0, 3, 0), (0, 0, 3))
    anchors = [mm.Vec3(2.95, 0, 0), mm.Vec3(1, 1, 1)] * u.nanometer
    force = ca_springs(mm, [0], anchors, 500)
    system.addForce(force)
    context = mm.Context(
        system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference")
    )

    def energy(x: float) -> float:
        context.setPositions([(x, 0, 0), (1.2, 0, 0)])
        state = context.getState(getForces=True, getEnergy=True)
        return float(state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole))

    h = 1e-5
    gradient = (energy(0.05 + h) - energy(0.05 - h)) / (2 * h)
    assert energy(0.05) == pytest.approx(2.5)
    forces = (
        context.getState(getForces=True)
        .getForces()
        .value_in_unit(u.kilojoule_per_mole / u.nanometer)
    )
    assert forces[0][0] == pytest.approx(-50)
    assert forces[0][0] == pytest.approx(-gradient, abs=1e-7)
    assert tuple(forces[1]) == (0, 0, 0)
    context.setParameter("k_ca", 0)
    assert energy(0.05) == 0
    assert tuple(
        context.getState(getForces=True)
        .getForces()
        .value_in_unit(u.kilojoule_per_mole / u.nanometer)[0]
    ) == (0, 0, 0)


def test_minimized_reference_excluded_from_npt_statistics(
    solvated: ProteinWaterPlan,
) -> None:
    np = pytest.importorskip("numpy")
    from kidepolku._protein_measure import measure

    review = dict(solvated.review, nvt_steps=500, npt_steps=500)
    reference = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
    # Dilation about the centroid has an analytic RMSD of 0.075 nm after fitting.
    expanded = 1.1 * reference + 1
    _, reading = measure(
        solvated._model.topology,
        review,
        [(float(299 + i % 3),) for i in range(100)],
        ("Temperature",),
        (K,),
        [27.0] * 100,
        [reference, *([expanded] * 100)],
        None,
    )
    assert reading["steps"] == list(range(505, 1001, 5))
    assert reading["times_ps"] == pytest.approx([1.01 + 0.01 * i for i in range(100)])
    metric = reading["metrics"]["ca_rmsd"]
    assert metric["values"] == pytest.approx([0.075] * 100)
    assert metric["mean"] == pytest.approx(0.075)
    assert metric["sem"] is None


def test_packaged_recording_matches_original_measurements(tmp_path: Path) -> None:
    session = Session(tmp_path, None, True)
    try:
        with session.dock_lock:
            data = session.dispatch("protein-water", {"action": "example"})
        record, review, series = data["record"], data["review"], data["measurements"]
        assert record["preparation"] == review
        assert review["source_sha256"] == sha256(brd4_source()).hexdigest()
        assert review["sodium_ions"] - review["chloride_ions"] == -1
        assert review["total_atoms"] == 24182
        assert record["nvt_steps"] == record["npt_steps"] == 500
        assert (
            record["sha256"]["measurements.json"]
            == sha256(json.dumps(series, allow_nan=False).encode()).hexdigest()
        )
        assert series["steps"] == list(range(505, 1001, 5))
        assert len(series["metrics"]) == 8
        for metric in series["metrics"].values():
            assert len(metric["values"]) == 100
            assert metric["mean"] == pytest.approx(sum(metric["values"]) / 100)
            if metric["drift"]:
                assert metric["sem"] is None
        parent = record
        for data_block, start, end in zip(
            data["continuations"], (1000, 1500), (1500, 2500), strict=True
        ):
            child, series = data_block["record"], data_block["measurements"]
            original = (json.dumps(parent, indent=2, allow_nan=False) + "\n").encode()
            link = child["checkpoint"]["parent"]
            assert link["parent_sha256"] == sha256(original).hexdigest()
            assert link["parent_checkpoint_sha256"] == parent["sha256"]["restart.chk"]
            assert child["sha256"]["resume.xml"] == parent["sha256"]["final.xml"]
            assert child["preparation"] == data_block["review"] == review
            assert series["steps"] == list(range(start + 5, end + 1, 5))
            assert (
                child["sha256"]["measurements.json"]
                == sha256(json.dumps(series, allow_nan=False).encode()).hexdigest()
            )
            parent = child
        for item in (data, *data["continuations"]):
            report = item["structure"]
            native = item["record"]
            raw = (json.dumps(native, indent=2, allow_nan=False) + "\n").encode()
            evidence = report["provenance"]
            assert evidence["block_sha256"] == [sha256(raw).hexdigest()]
            assert evidence["dcd_sha256"] == [native["sha256"]["npt.dcd"]]
            assert evidence["system_sha256"] == native["sha256"]["npt.xml"]
            assert report["steps"] == item["measurements"]["steps"]
            assert report["times_ps"] == item["measurements"]["times_ps"]
            assert len(report["labels"]) == len(report["ca_rmsf_nm"]) == 127
            assert min(report["ca_rmsf_nm"]) > 0
            count = report["frames"]
            assert len(report["dssp"]) == len(report["gyration"]["values"]) == count
            assert all(len(row) == 127 and set(row) <= set("HEC") for row in report["dssp"])
            assert report["backbone"]["pairs"]
            totals = [0] * count
            for hit in report["backbone"]["pairs"]:
                frames = hit["present_frames"]
                assert frames == sorted(set(frames))
                assert hit["occupancy"] == len(frames) / count
                for i in frames:
                    assert 0 <= i < count
                    totals[i] += 1
            assert totals == report["backbone"]["counts"]
        # Reference checks on the recorded 100 startup frames, read separately
        # through MDAnalysis and superposed with MDTraj.
        startup = data["structure"]
        peak = max(startup["ca_rmsf_nm"])
        assert startup["labels"][startup["ca_rmsf_nm"].index(peak)] == "A PRO165"
        assert peak == pytest.approx(0.047059, abs=2e-6)
        assert startup["gyration"]["mean"] == pytest.approx(1.5216409944, abs=1e-8)
        assert sum(startup["backbone"]["counts"]) == 4362
        assert sum(row.count("H") for row in startup["dssp"]) == 6839
        assert not list(tmp_path.iterdir())
    finally:
        session.pool.shutdown()


@pytest.fixture(scope="module")
def original(
    solvated: ProteinWaterPlan, tmp_path_factory: pytest.TempPathFactory
) -> ProteinRun:
    with pytest.warns(RuntimeWarning, match="unavailable"):
        return solvated.run(
            backend=OpenMM(directory=tmp_path_factory.mktemp("checkpoint")), reviewed=True
        )


def test_native_restart_and_continuous_control(
    original: ProteinRun, prepared: PreparedProtein, tmp_path: Path
) -> None:
    mm = pytest.importorskip("openmm")
    np = pytest.importorskip("numpy")
    saved = ProteinRun.open(original.directory)
    assert saved.thermo == original.thermo
    assert saved.density.value == original.density.value
    plan = saved.review_extension(steps=25)
    assert plan["start_step"] == 30 and plan["end_step"] == 55
    assert (
        plan["parent_checkpoint_sha256"]
        == sha256((original.directory / "restart.chk").read_bytes()).hexdigest()
    )
    assert plan["additional_ps"] == 0.05
    with pytest.warns(RuntimeWarning, match="unavailable"):
        after = saved.extend_npt(steps=25, reviewed=True, directory=tmp_path / "after")
    assert after.measurements["times_ps"] == pytest.approx([0.07, 0.08, 0.09, 0.10, 0.11])
    assert [r.step for r in after.thermo] == [35, 40, 45, 50, 55]
    assert struct.unpack_from("<iii", after.trajectory.read_bytes(), 8) == (5, 35, 5)
    assert not (after.directory / "after-nvt.xml").exists()
    entry = json.loads((after.directory / "provenance.json").read_bytes())
    assert entry["checkpoint"]["parent"] == plan
    assert entry["nvt_steps"] == 0
    assert entry["sha256"]["minimized.xml"] == plan["reference_sha256"]
    assert entry["sha256"]["resume.xml"] == plan["parent_state_sha256"]

    def xml(path: Path) -> Any:
        return mm.XmlSerializer.deserialize(path.read_text())

    loaded = xml(after.directory / "resume.xml")
    parent = xml(original.directory / "final.xml")
    assert loaded.getStepCount() == parent.getStepCount() == 30
    assert loaded.getTime() == parent.getTime()
    assert loaded.getParameters()["k_ca"] == 0
    for name in ("getPositions", "getVelocities", "getPeriodicBoxVectors"):
        assert np.array_equal(
            getattr(parent, name)(asNumpy=True), getattr(loaded, name)(asNumpy=True)
        )
    with pytest.warns(RuntimeWarning, match="unavailable"):
        continuous = prepared.in_water(
            seed=84,
            nvt_steps=5,
            npt_steps=50,
            salt=0 * mol_per_liter,
            ca_restraint=500 * kJ_per_mol / nm**2,
        ).run(backend=OpenMM(directory=tmp_path / "continuous"), reviewed=True)
    window = saved.npt_window(after)
    assert window["steps"] == continuous.measurements["steps"]
    tolerances = {
        "temperature": 0.001,
        "pressure": 5,
        "potential_energy": 0.05,
        "kinetic_energy": 0.05,
        "total_energy": 0.05,
        "volume": 1e-8,
        "density": 1e-6,
        "ca_rmsd": 1e-6,
    }
    for key, tol in tolerances.items():
        assert window["metrics"][key]["values"] == pytest.approx(
            continuous.measurements["metrics"][key]["values"], abs=tol, rel=0
        )
        assert window["metrics"][key]["sem"] is None
    with pytest.warns(RuntimeWarning, match="unavailable"):
        next_run = ProteinRun.open(after.directory).extend_npt(
            steps=25, reviewed=True, directory=tmp_path / "next"
        )
    report = saved.npt_window(after, next_run, discard=3)
    assert report["discarded_samples"] == 3 and report["frames"] == 12
    assert report["steps"] == list(range(25, 81, 5))
    for other in (saved, continuous, next_run):
        with pytest.raises(ValueError, match="consecutive"):
            saved.npt_window(other)
    with pytest.raises(ValueError, match="Retain"):
        saved.npt_window(discard=4)
    assert original.review_extension(steps=25) == plan


@pytest.mark.parametrize("steps", [True, 0, 1, 24, 30, 5025, 25.0])
def test_bad_extra_steps(original: ProteinRun, steps: int) -> None:
    with pytest.raises(ValueError, match="steps"):
        original.review_extension(steps=steps)


@pytest.mark.parametrize(
    "name",
    [
        "restart.chk",
        "npt.xml",
        "integrator.xml",
        "solvated.pdb",
        "final.xml",
        "minimized.xml",
        "measurements.json",
        "npt.dcd",
    ],
)
def test_restart_tampering(original: ProteinRun, tmp_path: Path, name: str) -> None:
    folder = tmp_path / "copy"
    shutil.copytree(original.directory, folder)
    saved = ProteinRun.open(folder)
    (folder / name).write_bytes(b"edited")
    with pytest.raises(ValueError, match="hash mismatch"):
        saved.extend_npt(steps=25, reviewed=True, directory=tmp_path / "failed")
    assert not (tmp_path / "failed").exists()


def test_refuse_stale_review_and_incompatible_runtime(
    original: ProteinRun, tmp_path: Path
) -> None:
    folder = tmp_path / "copy"
    shutil.copytree(original.directory, folder)
    saved = ProteinRun.open(folder)
    with pytest.raises(ValueError, match="Review"):
        saved.extend_npt(steps=25)
    with pytest.raises(ValueError, match="separate"):
        saved.extend_npt(steps=25, reviewed=True, directory=folder / "subdir")
    with patch("kidepolku._protein_checkpoint._runtime", return_value={}):
        with pytest.raises(ValueError, match="Incompatible"):
            saved.extend_npt(steps=25, reviewed=True, directory=tmp_path / "child")
    record = folder / "provenance.json"
    changed = json.loads(record.read_bytes())
    changed["checkpoint"]["end_step"] += 1
    record.write_text(json.dumps(changed))
    with pytest.raises(ValueError, match="changed"):
        saved.review_extension(steps=25)
    with pytest.raises(ValueError, match="clock"):
        ProteinRun.open(folder)
    record.write_text("{}")
    with pytest.raises(ValueError, match="native checkpoint"):
        ProteinRun.open(folder)
    assert not (tmp_path / "child").exists()


def test_structural_window_across_checkpoints(original: ProteinRun, tmp_path: Path) -> None:
    md = pytest.importorskip("mdtraj")
    np = pytest.importorskip("numpy")
    mm = pytest.importorskip("openmm")
    with pytest.warns(RuntimeWarning, match="unavailable"):
        following = original.extend_npt(
            steps=25, reviewed=True, directory=tmp_path / "next"
        )
    report = original.protein_stability(following, discard=3)
    assert report["steps"] == list(range(25, 56, 5))
    assert report["times_ps"] == pytest.approx([0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11])
    assert report["labels"] == ["A SER42", "A MET43", "A ASN44", "A PRO45"]
    assert report["residue_numbers"] == [42, 43, 44, 45]
    assert report["frames"] == 7 and report["discarded_samples"] == 3
    assert report["gyration"]["sem"] is None and report["gyration"]["warnings"]
    assert report["backbone"]["pairs"] == [] and report["backbone"]["counts"] == [0] * 7
    assert report["provenance"]["dcd_sha256"] == [
        sha256(r.trajectory.read_bytes()).hexdigest() for r in (original, following)
    ]
    # Read the full solvated DCDs through MDTraj's high-level nm API and strip solvent independently.
    segments = [
        md.load_dcd(str(r.trajectory), top=str(r.directory / "solvated.pdb"))
        for r in (original, following)
    ]
    wet = md.join(segments)[3:]
    protein = wet.atom_slice(wet.topology.select("protein"))
    codes = ["".join(row) for row in md.compute_dssp(protein, simplified=True)]
    assert report["dssp"] == codes
    ca = protein.atom_slice(protein.topology.select("name CA"))
    ca.superpose(ca, 0)
    assert report["ca_rmsf_nm"] == pytest.approx(md.rmsf(ca, None), abs=2e-6, rel=0)
    assert min(report["ca_rmsf_nm"]) > 0
    system = mm.XmlSerializer.deserialize((original.directory / "npt.xml").read_text())
    weights = np.array(
        [
            system.getParticleMass(i).value_in_unit(mm.unit.dalton)
            for i in range(protein.n_atoms)
        ]
    )
    # Pair-distance identity for Rg squared, independent of any COM calculation.
    xyz = protein.xyz.astype(float)
    squared = ((xyz[:, None, :, :] - xyz[:, :, None, :]) ** 2).sum(axis=-1)
    expected = np.sqrt(
        np.einsum("i,fij,j->f", weights, squared, weights) / (2 * weights.sum() ** 2)
    )
    assert report["gyration"]["values"] == pytest.approx(expected, abs=1e-7, rel=0)
    assert report["provenance"]["mass_g_mol"] == pytest.approx(weights.sum())
    assert (
        original.protein_stability(following, discard=5)["ca_rmsf_nm"]
        == following.protein_stability()["ca_rmsf_nm"]
    )
    with pytest.raises(ValueError, match="consecutive"):
        original.protein_stability(original)
    with pytest.raises(ValueError, match="Retain"):
        original.protein_stability(discard=4)


def test_studio_stability_requires_local_run(original: ProteinRun, tmp_path: Path) -> None:
    pytest.importorskip("mdtraj")
    session = Session(tmp_path, None, True)
    try:
        key = session.water_reviews._result(original)["key"]
        query = dict(action="protein-stability", key=key)
        for changes in (dict(key="unknown"), dict(directory="outside"), dict(steps=50)):
            with pytest.raises(ValueError, match="session"):
                session.dispatch("protein-water", query | changes)
        before = list(tmp_path.iterdir())
        data = session.dispatch("protein-water", query)
        assert data["frames"] == 5
        assert data["steps"] == original.measurements["steps"]
        assert list(tmp_path.iterdir()) == before
        with patch("kidepolku._protein_stability.import_module", side_effect=ImportError):
            with pytest.raises(RuntimeError, match="openmm,mdtraj"):
                original.protein_stability()
    finally:
        session.pool.shutdown()


@pytest.mark.parametrize(
    ("damage", "message"),
    [
        ("bytes", "hash mismatch"),
        ("step", "sample clock"),
        ("atoms", "atom count"),
        ("box", "cells"),
        ("split", "bond lengths"),
        ("mass", "positive OpenMM mass"),
        ("identity", "ordered preparation"),
    ],
)
def test_stability_refuses_inconsistent_evidence(
    original: ProteinRun, tmp_path: Path, damage: str, message: str
) -> None:
    pytest.importorskip("mdtraj")
    folder = tmp_path / "copy"
    shutil.copytree(original.directory, folder)
    manifest = folder / "provenance.json"
    info = json.loads(manifest.read_bytes())
    file = folder / "npt.dcd"
    if damage == "mass":
        file = folder / "npt.xml"
        xml = file.read_text()
        start = xml.index('<Particle mass="') + len('<Particle mass="')
        file.write_text(xml[:start] + "0" + xml[xml.index('"', start) :])
    elif damage == "identity":
        info["preparation"]["ca_indices"].reverse()
    else:
        raw = bytearray(file.read_bytes())
        if damage == "box":
            struct.pack_into("<d", raw, 280, 40.0)
        elif damage == "split":
            struct.pack_into("<f", raw, 276 + 56 + 4, 100.0)
        else:
            struct.pack_into("<i", raw, 268 if damage == "atoms" else 12, 1)
        file.write_bytes(raw)
    if damage != "bytes":
        # Even a rewritten file inventory cannot make an inconsistent trajectory valid.
        info["sha256"][file.name] = sha256(file.read_bytes()).hexdigest()
        manifest.write_text(json.dumps(info))
    with pytest.raises(ValueError, match=message):
        ProteinRun.open(folder).protein_stability()
