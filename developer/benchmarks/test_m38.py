"""Scientific controls, refusal paths and independent parsing of the M38 record."""

import hashlib
import json
import math
import shutil
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import m38
import pytest

import kidepolku as kp
from kidepolku._portable import initial_state


@pytest.mark.parametrize("r", [0.35, 0.40])
def test_gradient_and_shift(r: float) -> None:
    """Check signs and dimensions against the negative derivative of the LJ energy."""

    def bare(x: float) -> float:
        return 3.984 * ((0.3405 / x) ** 12 - (0.3405 / x) ** 6)

    pair = m38.analytic(r)
    assert pair.energy_kJ_mol == pytest.approx(bare(r) - bare(0.85125), abs=1e-14)
    left, right = pair.forces_kJ_mol_nm
    assert left[0] == -right[0]
    assert (right[0] > 0) == (r == 0.35)
    for h, tolerance in [(1e-5, 1e-4), (1e-6, 1e-6), (1e-7, 1e-6)]:
        derivative = (bare(r - h) - bare(r + h)) / (2 * h)
        assert abs(right[0] - derivative) < tolerance


@pytest.mark.parametrize("r", [0, 0.85125, 1.0, math.nan])
def test_outside_pair_contract(r: float) -> None:
    """The interior derivative is undefined at the truncation boundary."""
    with pytest.raises(ValueError, match="interior"):
        m38.analytic(r)


@pytest.mark.parametrize("name", ["LAMMPS", "OpenMM", "GROMACS"])
def test_scientific_failures(name: str) -> None:
    """Plant wrong units, an unshifted energy, a sign swap and invalid vectors."""
    state = initial_state(m38.pair(0.4), 1)
    target = m38.analytic(0.4)
    base = m38.Snapshot("control", state.positions, state.velocities, target)
    assert not any(m38.validate(name, base, state, target).values())
    left, right = target.forces_kJ_mol_nm
    unshifted = 4 * 0.996 * ((0.3405 / 0.4) ** 12 - (0.3405 / 0.4) ** 6)
    for bad in (
        replace(target, energy_kJ_mol=unshifted),
        replace(target, energy_kJ_mol=target.energy_kJ_mol / 4.184),
        replace(target, energy_kJ_mol=math.inf),
        replace(target, forces_kJ_mol_nm=(right, left)),
        replace(
            target, forces_kJ_mol_nm=[[v / 41.84 for v in row] for row in (left, right)]
        ),
        replace(target, forces_kJ_mol_nm=(left, (right[0], math.nan, 0))),
        replace(target, forces_kJ_mol_nm=(left, (right[0], 1e-15, 0))),
        replace(target, forces_kJ_mol_nm=(left,)),
    ):
        with pytest.raises(ValueError):
            m38.validate(name, replace(base, reading=bad), state, target)
    with pytest.raises(ValueError, match="position"):
        m38.validate(name, replace(base, positions_nm=state.positions[::-1]), state, target)
    with pytest.raises(ValueError, match="velocity"):
        m38.validate(
            name, replace(base, velocities_nm_ps=state.velocities[::-1]), state, target
        )


def test_missing_engine_preserves_files(tmp_path: Path) -> None:
    """Require all three providers and preserve a pre-existing result."""
    path = tmp_path / "absent"
    with (
        patch("shutil.which", return_value=None),
        patch.object(kp.Simulation, "run") as run,
    ):
        assert m38.main([str(path)]) == 2
        run.assert_not_called()
    report = path / "report.json"
    original = report.read_bytes()
    record = json.loads(original)
    assert record["status"] == "UNVERIFIED" and "gmx" in record["reason"]
    assert "cases" not in record
    assert m38.main([str(path)]) == 2 and report.read_bytes() == original


@pytest.mark.parametrize("changed", ["epsilon", "shift", "cutoff"])
def test_different_model(tmp_path: Path, changed: str) -> None:
    """Refuse a different pair definition before any engine call."""
    sim = m38.pair(0.35)
    lj = kp.LennardJones.for_substance("argon")
    choices = {
        "epsilon": lj.with_parameters(epsilon=1.1 * kp.kJ_per_mol),
        "shift": lj.with_parameters(shift=False),
        "cutoff": lj.with_parameters(cutoff=0.8 * kp.nm),
    }
    with (
        patch.object(m38, "pair", return_value=replace(sim, potential=choices[changed])),
        patch.object(m38, "_providers", return_value={}),
        patch.object(kp.Simulation, "run") as run,
    ):
        data = m38.report(tmp_path)
    run.assert_not_called()
    assert data["status"] == "FAIL" and "cases" not in data


def test_native_replay(tmp_path: Path) -> None:
    """Validate all six real native samples and their hashes on two fresh runs."""
    if not shutil.which("gmx") or not shutil.which("lmp"):
        pytest.skip("Install GROMACS and LAMMPS for the M38 cross-check")
    pytest.importorskip("openmm")
    pytest.importorskip("MDAnalysis")
    first = tmp_path / "first"
    second = tmp_path / "second"
    assert m38.main([str(first)]) == 0
    assert m38.main([str(second)]) == 0
    payload = (first / "report.json").read_bytes()
    assert payload == (second / "report.json").read_bytes()
    report = json.loads(payload)
    assert report["status"] == "PASS"
    assert (
        report["runner_sha256"]
        == hashlib.sha256(Path(m38.__file__).read_bytes()).hexdigest()
    )
    for r, case in zip((0.35, 0.40), report["cases"], strict=True):
        assert case["distance_nm"] == r and case["step"] == 0 and case["atom_ids"] == [1, 2]
        engines = case["engines"]
        assert set(engines) == {"LAMMPS", "GROMACS", "OpenMM"}
        assert len(case["pairwise_abs"]) == 3
        expected_u = 3.984 * ((0.3405 / r) ** 12 - (0.3405 / r) ** 6 - 0.4**12 + 0.4**6)
        expected_f = 23.904 * (2 * (0.3405 / r) ** 12 - (0.3405 / r) ** 6) / r
        for name, row in engines.items():
            folder = first / f"r{r:.2f}" / name
            for filename, digest in row["inputs_sha256"].items():
                assert (
                    hashlib.sha256((folder / filename).read_bytes()).hexdigest() == digest
                )
            source = json.loads((folder / "provenance.json").read_bytes())
            assert source["steps"] == (0 if name == "GROMACS" else 1)
            assert source["inputs"] == case["inputs"]
            tol_u, tol_f = (5e-6, 2e-4) if name == "GROMACS" else (1e-9, 1e-9)
            assert abs(row["reading"]["energy_kJ_mol"] - expected_u) <= tol_u
            for sign, (x, y, z) in zip(
                (-1, 1), row["reading"]["forces_kJ_mol_nm"], strict=True
            ):
                assert abs(x - sign * expected_f) <= tol_f
                assert y == z == 0
        for key, delta in case["pairwise_abs"].items():
            a, b = (engines[n]["reading"] for n in key.split(" vs "))
            assert delta["energy_kJ_mol"] == abs(a["energy_kJ_mol"] - b["energy_kJ_mol"])
            assert delta["force_kJ_mol_nm"] == abs(
                a["forces_kJ_mol_nm"][1][0] - b["forces_kJ_mol_nm"][1][0]
            )
    folder = first / "r0.40" / "GROMACS"
    (folder / "run.mdp").write_text("nsteps = 1")
    with pytest.raises(ValueError, match="artifact mismatch"):
        m38._evidence(folder, "GROMACS", initial_state(m38.pair(0.4), 1))
