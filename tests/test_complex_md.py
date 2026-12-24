"""Docking handoff, interaction energetics and a real solvated startup."""

import csv
import json
import math
from hashlib import sha256
from importlib.util import find_spec
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import ComplexDynamics, ComplexRun, Docking, K, nm, ps
from kidepolku._complex_system import _append
from kidepolku.complex_md import _reference
from kidepolku.studio._docking import complex_dynamics


@pytest.mark.parametrize("rank", [False, 0, 6, -1, 1.0])
def test_explicit_rank(tmp_path: Path, rank: int) -> None:
    with pytest.raises(ValueError, match="one-based"):
        ComplexDynamics.open(tmp_path, pose=rank)


def test_control_is_specific(tmp_path: Path) -> None:
    assert _reference(b"different conformer") is None
    with (
        patch("kidepolku.complex_md._BCC", "bad"),
        pytest.raises(ValueError, match="integrity"),
    ):
        _reference(b"")
    with pytest.raises(ValueError, match="session"):
        complex_dynamics(dict(key="other", pose=1, action="review"), tmp_path, {})
    with pytest.raises(ValueError, match="settings"):
        complex_dynamics(
            dict(key="other", pose=1, action="review", directory="test"), tmp_path, {}
        )


@pytest.mark.parametrize(
    ("steps", "every", "seed"),
    [(1001, 10, 1), (200, 3, 1), (200, 1, 1), (0, 0, 1), (1, 1, False), (1, 1, 0)],
)
def test_bounds(tmp_path: Path, steps: int, every: int, seed: int) -> None:
    plan = ComplexDynamics(tmp_path, 1, b"{}")
    with pytest.raises(ValueError, match="Review"):
        plan.run(seed=1)
    with pytest.raises(ValueError, match="steps|seed"):
        plan.run(seed=seed, steps=steps, every=every, reviewed=True)


def test_nonbonded_cross_terms_and_exceptions() -> None:
    mm = pytest.importorskip("openmm")
    protein, ligand = mm.System(), mm.System()
    a, b = mm.NonbondedForce(), mm.NonbondedForce()
    protein.addParticle(12)
    protein.addForce(a)
    a.addParticle(1, 0.3, 0.2)
    for charge in [-0.5, 0.1]:
        ligand.addParticle(14)
        b.addParticle(charge, 0.4, 0.8)
    b.addException(0, 1, 0, 0.2, 0)
    ligand.addForce(b)
    assert _append(protein, ligand) == 1
    assert a.getExceptionParameters(0)[:2] == [1, 2]
    ctx = mm.Context(
        protein, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference")
    )
    ctx.setPositions([(0, 0, 0), (0.5, 0, 0), (0.9, 0, 0)])
    expected = sum(
        138.93545764438 * q / r + 4 * 0.4 * ((0.35 / r) ** 12 - (0.35 / r) ** 6)
        for r, q in ((0.5, -0.5), (0.9, 0.1))
    )
    actual = (
        ctx.getState(getEnergy=True)
        .getPotentialEnergy()
        .value_in_unit(mm.unit.kilojoule_per_mole)
    )
    assert actual == pytest.approx(expected, abs=1e-8)
    ligand.addConstraint(0, 1, 0.1)
    with pytest.raises(ValueError, match="unconstrained"):
        _append(protein, ligand)


def test_complex_startup(tmp_path: Path) -> None:
    for pkg in (
        "meeko",
        "vina",
        "rdkit",
        "openmm",
        "pdbfixer",
        "openff.toolkit",
        "openff.interchange",
        "openforcefields",
    ):
        pytest.importorskip(pkg)
    np = pytest.importorskip("numpy")
    dock = tmp_path / "docked"
    run = Docking.example().run(seed=42, exhaustiveness=1, reviewed=True, directory=dock)
    plan = run.dynamics(pose=1)
    assert plan.review["charges"] == "Recorded JQ1 AM1-BCC"
    assert plan.review["score_kcal_per_mol"] == run.poses[0].score_kcal_per_mol
    cache = {"test": run}
    review = complex_dynamics(dict(key="test", pose=1, action="review"), tmp_path, cache)
    assert review["plan"] == plan.review
    with pytest.raises(ValueError, match="Recheck"):
        complex_dynamics(
            dict(key="test", pose=1, action="run", review_id="changed", reviewed=True),
            tmp_path,
            cache,
        )
    if len(run.poses) > 1:
        assert run.dynamics(pose=2).review["pose_sha256"] != plan.review["pose_sha256"]
    out = tmp_path / "md"
    result = plan.run(seed=42, steps=10, every=5, reviewed=True, directory=out)
    p = result.provenance
    sys = p["system"]
    assert abs(sys["charge_e"]) < 1e-6
    assert sys["ions"]["Cl"] - sys["ions"]["Na"] == 2
    assert sys["protein_sites"] == 2121 and sys["ligand_sites"] == 57
    assert sys["sites"] == 2121 + 57 + 3 * sys["waters"] + sum(sys["ions"].values())
    assert p["minimized_kJ_mol"] < p["packed_kJ_mol"]
    assert p["analysis"]["alpha_carbons"] == 127 and p["analysis"]["ligand_heavy"] == 31
    for name, digest in p["sha256"].items():
        assert sha256((out / name).read_bytes()).hexdigest() == digest
    assert math.fsum(
        json.loads((out / "charges.json").read_bytes())["applied_e"]
    ) == pytest.approx(1)
    motion = json.loads((out / "motion.json").read_bytes())
    ligand = [i for i, a in enumerate(motion["atoms"]) if a["ligand"]]
    assert len(ligand) == 31
    assert len(list(csv.DictReader((out / "samples.csv").read_text().splitlines()))) == 3
    assert [s.time.to(ps).value for s in result.samples] == [0, 0.005, 0.01]
    assert result.samples[0].ligand_rmsd.to(nm).value == pytest.approx(0, abs=1e-12)
    assert result.samples[-1].ligand_rmsd.to(nm).value > 0
    for frame, sample in zip(motion["frames"], result.samples, strict=True):
        assert 0 < sample.temperature.to(K).value < 1000
        xyz = np.asarray(frame["points_nm"])
        dist = np.linalg.norm(xyz[ligand, None, :] - xyz[None, : ligand[0], :], axis=2)
        assert dist.min() == pytest.approx(sample.closest_distance.to(nm).value, abs=2e-6)
        assert np.count_nonzero(dist <= 0.4) == sample.contacts
    assert ComplexRun.open(out).samples == result.samples
    if find_spec("mdtraj") is not None:
        stage = result.stability()["stages"][0]
        assert not stage["pressure_available"] and len(stage["rmsf"]) == 127
        assert stage["metrics"]["temperature"]["sem"] is None
        assert sum(len(row["frames"]) for row in stage["contacts"]) == sum(
            s.contacts for s in result.samples
        )
        eq = result.equilibrate(
            seed=84,
            nvt_steps=10,
            npt_steps=30,
            every=5,
            reviewed=True,
            directory=tmp_path / "eq",
        )
        assert eq.samples[0].temperature.value == pytest.approx(
            result.samples[-1].temperature.value, rel=1e-5
        )
        assert all(s.pressure is not None for s in eq.samples)
        report = eq.stability()
        assert [(a["ensemble"], a["frames"]) for a in report["stages"]] == [
            ("NVT", 3),
            ("NPT", 6),
        ]
        assert report["stages"][1]["metrics"]["pressure"]["target"] == 1
        assert report["stages"][0]["metrics"]["pressure"]["target"] is None
        with pytest.raises(ValueError, match="startup"):
            eq.equilibrate(seed=90, reviewed=True)
        assert eq.samples[-1].volume is not None
        assert eq.samples[-1].volume.to(nm**3).value == pytest.approx(
            math.prod(eq.provenance["equilibration"]["cells_nm"][-1])
        )
        with pytest.raises(ValueError, match="extension blocks"):
            eq.npt_window()
        first = eq.extend_npt(
            steps=10, every=5, seed=114, reviewed=True, directory=tmp_path / "first"
        )
        assert [x.step for x in first.samples] == [45, 50]
        assert first.provenance["extension"]["mode"] == "state"
        assert (
            first.provenance["sha256"]["reference.xml.gz"]
            == eq.provenance["sha256"]["initial.xml.gz"]
        )
        with patch("kidepolku._complex_extension._runtime", return_value={}):
            with pytest.raises(ValueError, match="Incompatible checkpoint"):
                first.extend_npt(steps=10, every=5, reviewed=True)
        second = ComplexRun.open(first.directory).extend_npt(
            steps=10, every=5, reviewed=True, directory=tmp_path / "second"
        )
        assert [x.step for x in second.samples] == [55, 60]
        header = json.loads((second.directory / "trajectory.dcd.atoms.json").read_bytes())
        assert header["time_origin_step"] == 55
        assert second.provenance["extension"]["mode"] == "checkpoint"
        assert (
            second.provenance["extension"]["parent_checkpoint_sha256"]
            == sha256((first.directory / "restart.chk").read_bytes()).hexdigest()
        )
        assert second.stability()["stages"][0]["times_ps"] == pytest.approx([0.055, 0.06])
        for block in (result, eq, first, second):
            interaction = block.interactions()
            assert interaction["sha256"]["placed.sdf"] == p["sha256"]["placed.sdf"]
            for phase in interaction["stages"]:
                native = [x for x in block.samples if x.ensemble == phase["ensemble"]]
                assert phase["steps"] == [x.step for x in native]
                assert phase["times_ps"] == [x.time.value for x in native]
                for i, reading in enumerate(native):
                    assert (
                        sum(i in row["frames"] for row in phase["pairs"]["contact"])
                        == reading.contacts
                    )
            hydration = block.water_bridges()
            assert hydration["source_sha256"] == interaction["source_sha256"]
            assert hydration["water_count"] == sys["waters"]
            for wet, dry in zip(hydration["stages"], interaction["stages"], strict=True):
                assert wet["steps"] == dry["steps"] and wet["ensemble"] == dry["ensemble"]
                assert all(
                    0 <= b <= a
                    for a, b in zip(
                        wet["pocket_counts"], wet["bridging_water_counts"], strict=True
                    )
                )

        assert [x["ensemble"] for x in eq.interactions()["stages"]] == ["NVT", "NPT"]
        motion = eq.ligand_stability()
        assert motion["max_saved_rmsd_difference_nm"] < 2e-5
        assert [x["ensemble"] for x in motion["stages"]] == ["NVT", "NPT"]
        assert motion["stages"][0]["frames"][0]["values"]["pose_rmsd"] == 0
        pocket = eq.pocket_dynamics()
        assert pocket["view"]["atoms"] == motion["view"]["atoms"]
        assert len(pocket["tools"]) == 10
        assert pocket["stages"][0]["metrics"]["backbone_rmsd"][0]["series"][0] == 0
        assert pocket["stages"][1]["metrics"]["backbone_rmsd"][0]["series"][0] > 0
        with pytest.raises(ValueError, match="extension"):
            first.pocket_dynamics()
        joined = first.npt_window(second)
        assert joined["frames"] == 4 and joined["discarded_samples"] == 0
        assert joined["metrics"]["pressure"]["sem"] is None
        assert first.npt_window(second, discard=1)["times_ps"] == pytest.approx(
            [0.05, 0.055, 0.06]
        )
        for incorrect in (first, second):
            with pytest.raises(ValueError, match="consecutive"):
                second.npt_window(incorrect)
        with pytest.raises(ValueError, match="retain"):
            first.npt_window(second, discard=3)
        (first.directory / "placed.sdf").write_bytes(b"changed")
        with pytest.raises(ValueError, match="hash mismatch for placed"):
            first.interactions()
        (second.directory / "restart.chk").write_bytes(b"damaged")
        with pytest.raises(ValueError, match="hash mismatch for restart"):
            second.extend_npt(steps=10, every=5, reviewed=True)
        (eq.directory / "trajectory.dcd.atoms.json").write_text("{}")
        with pytest.raises(ValueError, match="hash mismatch"):
            eq.stability()
    (dock / "pose-1.pdb").write_bytes((dock / "pose-1.pdb").read_bytes() + b" ")
    with pytest.raises(ValueError, match="hash mismatch"):
        plan.run(seed=42, reviewed=True, directory=tmp_path / "invalid")
    assert not (tmp_path / "invalid").exists()
    (dock / "docking.json").write_text("{}")
    with pytest.raises(ValueError, match="changed"):
        run.dynamics(pose=1)


def test_local_anion_charges(tmp_path: Path) -> None:
    import shutil

    from kidepolku.complex_md import _charges

    if not shutil.which("antechamber") or not shutil.which("sqm"):
        pytest.skip("Optional AmberTools installation")
    chem = pytest.importorskip("rdkit.Chem")
    tools = pytest.importorskip("rdkit.Chem.AllChem")
    mol = chem.AddHs(chem.MolFromSmiles("CC[O-]"))
    assert tools.EmbedMolecule(mol, randomSeed=42) == 0
    q = _charges(mol, None, tmp_path)
    assert len(q) == 8 and math.fsum(q) == pytest.approx(-1)
    info = json.loads((tmp_path / "ambertools" / "provenance.json").read_bytes())
    command = info["command"]
    assert command[command.index("-nc") + 1] == "-1"
    assert command[command.index("-j") + 1] == "5"


def test_studio_review_does_not_compete_with_calculations(tmp_path: Path) -> None:
    from kidepolku.studio._server import Session

    session = Session(tmp_path, None, True)
    try:
        with (
            session.dock_lock,
            patch(
                "kidepolku.studio._server.docking", return_value={"review_id": "id"}
            ) as review,
        ):
            assert session.dispatch("docking", {"action": "review"})["review_id"] == "id"
            review.assert_called_once()
            for action in ("complex", "docking"):
                with pytest.raises(ValueError, match="active"):
                    session.dispatch(action, {"action": "run"})
    finally:
        session.pool.shutdown()
