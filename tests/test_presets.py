"""Verify the bundled reference model and its attribution through both plan types."""

import json
from dataclasses import replace
from pathlib import Path

import pytest

from kidepolku import (
    LAMMPS,
    NVT,
    Atom,
    Box,
    J,
    K,
    LennardJones,
    Provenance,
    Simulation,
    System,
    UnitError,
    angstrom,
    e,
    fs,
    g_per_mol,
    kJ_per_mol,
    mol,
    nm,
)
from kidepolku.lammps.inputs import render_inputs

REFERENCE = LennardJones(0.996 * kJ_per_mol, 0.3405 * nm, 2.5 * 0.3405 * nm, shift=True)


def simulation(potential: LennardJones) -> Simulation:
    atom = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
    system = System.from_atoms([atom] * 8, Box.cubic(2.2 * nm)).on_grid((2, 2, 2))
    return Simulation(system, NVT(85 * K), 2 * fs, 42, potential)


def test_argon_matches_the_explicit_example() -> None:
    model = LennardJones.for_substance(" Argon ")
    assert model == REFERENCE
    assert model.epsilon.to(J / mol).value == round(119.8 * 8.314462618)
    assert model.sigma.to(angstrom).value == 3.405
    assert model.cutoff.to(nm).value == pytest.approx(0.85125)
    assert model.shift is True
    assert model.overrides == {}
    assert model.preset is not None
    assert model.preset.substance == "argon"
    assert model.preset.database_version == "1"
    assert "sigma/r" in model.preset.form
    assert "tail" in model.preset.notes
    assert model.source and "10.1063/1.1763936" in model.source
    assert render_inputs(simulation(model), 20) == render_inputs(simulation(REFERENCE), 20)


def test_override_preserves_reference_and_other_values() -> None:
    base = LennardJones.for_substance("argon")
    changed = base.with_parameters(cutoff=0.9 * nm)
    assert changed == LennardJones.for_substance("argon", cutoff=0.9 * nm)
    assert changed.parameters == {**base.parameters, "cutoff": 0.9 * nm}
    assert changed.source == base.source
    assert changed.overrides == {"cutoff": 0.9 * nm}
    twice = changed.with_parameters(sigma=0.35 * nm, shift=False)
    assert twice.cutoff == changed.cutoff
    assert twice.overrides == {"cutoff": 0.9 * nm, "sigma": 0.35 * nm, "shift": False}
    assert changed.with_parameters(cutoff=base.cutoff).overrides == {}
    assert base.with_parameters(sigma=3.405 * angstrom).overrides == {}
    snapshot = base.parameters
    snapshot["epsilon"] = 1 * kJ_per_mol
    assert base.parameters == REFERENCE.parameters
    assert LennardJones.for_substance("argon") == REFERENCE


def test_preset_reuses_quantity_validation_and_suggests_names() -> None:
    with pytest.raises(UnitError, match="cutoff"):
        LennardJones.for_substance("argon", cutoff=5 * fs)
    with pytest.raises(UnitError, match="epsilon"):
        LennardJones.for_substance("argon").with_parameters(epsilon=10 * J)
    with pytest.raises(ValueError, match="sigma"):
        LennardJones.for_substance("argon", sigma=0 * nm)
    with pytest.raises(ValueError, match=r"Unknown.*unobtainium.*Available.*argon"):
        LennardJones.for_substance("unobtainium")


def test_lammps_plan_records_original_and_changed_parameters(tmp_path: Path) -> None:
    model = LennardJones.for_substance("argon", cutoff=9 * angstrom)
    changed = replace(model, shift=False, epsilon=950 * J / mol)
    LAMMPS(directory=tmp_path).prepare(simulation(changed), 20)
    record = json.loads((tmp_path / "provenance.json").read_text())
    potential = record["inputs"]["potential"]
    assert potential["cutoff_nm"] == 0.9 and potential["shift"] is False
    preset = potential["preset"]
    assert preset["name"] == "argon-lj-12-6"
    assert preset["substance"] == "argon"
    assert preset["database_version"] == "1"
    assert preset["source"] == model.source
    assert preset["defaults"] == {
        "epsilon_kJ_per_mol": 0.996,
        "sigma_nm": 0.3405,
        "cutoff_nm": pytest.approx(0.85125),
        "shift": True,
    }
    assert preset["overrides"] == {
        "epsilon_kJ_per_mol": 0.95,
        "cutoff_nm": 0.9,
        "shift": False,
    }


def test_default_plan_does_not_infer_attribution_from_numbers(tmp_path: Path) -> None:
    base = LennardJones.for_substance("argon")
    plain = Provenance(simulation(REFERENCE).run(20)).export(tmp_path / "plain.json")
    cited = Provenance(simulation(base).run(20)).export(tmp_path / "cited.json")
    assert REFERENCE.source is None and REFERENCE.preset is None
    manual = json.loads(plain.read_text())["inputs"]["potential"]
    catalogued = json.loads(cited.read_text())["inputs"]["potential"]
    assert catalogued.pop("preset")["overrides"] == {}
    assert catalogued == manual
