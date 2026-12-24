"""Solvation of reviewed chains, restrained warmup, handoff and Studio consent."""

import base64
import csv
import json
import random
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
        assert not list(tmp_path.iterdir())
    finally:
        session.pool.shutdown()
