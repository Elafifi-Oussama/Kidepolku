"""Water recipe round trips, fixed forms and independent checks of periodic runs."""

import math
import shutil
from dataclasses import replace
from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest

from kidepolku import (
    K,
    LigandPreparation,
    OpenMM,
    WaterProtocol,
    bar,
    g_per_cm3,
    mol_per_liter,
    nm,
    ps,
)
from kidepolku.studio._history import _check_shapes
from kidepolku.studio._server import Session

Data = dict[str, Any]


def recipe() -> WaterProtocol:
    return WaterProtocol(
        name="Salt test",
        reference_ph=7.4,
        concentration=0.1 * mol_per_liter,
        density=1 * g_per_cm3,
        charges="Gasteiger",
        nacl_pairs=1,
        force_field="2.3.0",
        box_shape="orthorhombic",
    )


def test_portable_settings_are_not_a_saved_chemical_decision() -> None:
    p = recipe()
    assert WaterProtocol.from_json(p.to_json()) == p
    assert "counterion" not in p.settings and "smiles" not in p.settings
    for bad in [
        p.to_json().replace("7.4", "5.5"),
        p.to_json().replace("TIP3P", "SPC"),
        p.to_json().replace("nacl_pairs", "salt"),
        "[]",
        "{",
        "x" * 8193,
        '{"name": "a", "name": "b"}',
    ]:
        with pytest.raises(ValueError):
            WaterProtocol.from_json(bad)
    with pytest.raises(ValueError):
        WaterProtocol.from_settings(dict(p.settings, command="ignored"))
    assert (
        replace(p, force_field="2.2.1").settings["field_sha256"]
        != p.settings["field_sha256"]
    )


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("nacl_pairs", 0.5),
        ("nacl_pairs", True),
        ("nacl_pairs", 6),
        ("charges", "zero"),
        ("pre_optimize", "auto"),
        ("reference_ph", math.nan),
        ("reference_ph", True),
        ("reference_ph", -1),
        ("reference_ph", 15),
        ("name", ""),
        ("name", "x\ny"),
        ("force_field", "../test"),
        ("box_shape", "sphere"),
        ("concentration", 1 * nm),
        ("density", 1.3 * g_per_cm3),
    ],
)
def test_bad_protocol(key: str, value: Any) -> None:
    with pytest.raises(ValueError):
        replace(recipe(), **{key: value})


@pytest.mark.parametrize(
    ("smiles", "form", "charge", "h", "ion"),
    [
        ("CC(=O)O", "carboxylic acid", 0, 4, None),
        ("CC(=O)O", "carboxylate", -1, 3, "Na+"),
        ("CN", "ammonium", 1, 6, "Cl-"),
        ("C[NH3+]", "amine", 0, 5, None),
        ("CCO", "as supplied", 0, 6, None),
    ],
)
def test_selected_form_and_pH_context(
    smiles: str, form: str, charge: int, h: int, ion: str | None
) -> None:
    pytest.importorskip("rdkit")
    ligand = LigandPreparation.from_smiles(smiles)
    p = recipe()
    s = p.prepare(ligand, form=form, counterion=ion)
    assert sum(a.symbol == "H" for a in s.molecule.atoms) == h
    assert s.sodium_count - s.chloride_count + charge == 0
    assert s.sodium_count + s.chloride_count == 2 + abs(charge)
    assert s.parameters["initial_added_NaCl_mol_per_L"] == pytest.approx(0.1)
    assert ligand.forms[form]["charge_e"] == charge
    changed = replace(p, reference_ph=3.0)
    assert p.fingerprint != changed.fingerprint
    assert s.molecule == changed.prepare(ligand, form=form, counterion=ion).molecule
    assert (
        replace(p, pre_optimize="MMFF94")
        .prepare(ligand, form=form, counterion=ion)
        .molecule
        != s.molecule
    )
    for other in (None, "Na+", "Cl-"):
        if other != ion:
            with pytest.raises(ValueError, match="counterion"):
                p.prepare(ligand, form=form, counterion=other)


def test_failed_model_stops_before_packing() -> None:
    pytest.importorskip("rdkit")
    ligand = LigandPreparation.from_smiles("CC(=O)O")
    p = recipe()
    with patch("kidepolku._solution_openmm.run") as engine:
        with pytest.raises(ValueError, match="reviewed"):
            p.prepare(ligand, form="ammonium", counterion="Cl-")
        with pytest.raises(ValueError, match="neutral"):
            replace(p, charges="AM1-BCC").prepare(
                ligand, form="carboxylate", counterion="Na+"
            )
        with pytest.raises(ValueError, match="charged sites"):
            p.prepare(
                LigandPreparation.from_smiles("[NH3+]CC(=O)[O-]"),
                form="as supplied",
                counterion=None,
            )
        s = p.prepare(ligand, form="carboxylate", counterion="Na+")
        with pytest.raises(ValueError, match="NVT"):
            s.simulate(
                temperature=300 * K, duration=0.1 * ps, pressure=1 * bar, backend=OpenMM()
            )
        engine.assert_not_called()


@pytest.mark.parametrize("concentration", [0.05, 0.1, 0.15, 0.2])
def test_volume_and_shortest_edge(concentration: float) -> None:
    pytest.importorskip("rdkit")
    p = replace(recipe(), concentration=concentration * mol_per_liter)
    ligand = LigandPreparation.from_smiles("CCO")
    for shape in ("cubic", "orthorhombic"):
        s = replace(p, box_shape=shape).prepare(ligand, form="as supplied", counterion=None)
        x, y, z = (v.to(nm).value for v in s.box_lengths)
        assert x == y and x > 1.8
        assert z / x == pytest.approx(1.2 if shape == "orthorhombic" else 1)
        assert 1 / (x * y * z * 1e-24 * 6.02214076e23) == pytest.approx(
            concentration, abs=1e-12
        )


def request_for(session: Session, source: Data) -> Data:
    checked = session.dispatch("prepare-ligand", dict(source, action="review"))
    options = dict(
        name="Water test",
        reference_ph=7.4,
        concentration_mol_L=0.1,
        density_g_cm3=1,
        nacl_pairs=1,
        charges="Gasteiger",
        box_shape="orthorhombic",
        force_field="2.3.0",
        pre_optimize=None,
    )
    return dict(
        source=source,
        review_id=checked["review_id"],
        form="carboxylate",
        counterion="Na+",
        options=options,
        engine="OpenMM",
        temperature=300,
        duration=0.1,
        pressure=None,
    )


def test_session_uses_the_exact_parent_and_rechecks_protocol(tmp_path: Path) -> None:
    pytest.importorskip("rdkit")
    s = Session(tmp_path, None, True)
    req = request_for(s, dict(key="702", cid=702, seed=42))
    req.update(form="as supplied", counterion=None)
    exported = s.dispatch("water-protocol", dict(options=req["options"]))
    assert s.dispatch("water-protocol", dict(text=exported["text"])) == exported
    with patch(
        "kidepolku.studio._water_protocol.providers",
        return_value={"OpenMM": {"reason": "Unavailable"}},
    ):
        plan = s.dispatch("review-solution", req)
        assert plan["identity"]["preparation"]["parent_review"]["source"]["cid"] == 702
        assert plan["settings"]["protocol_sha256"] == exported["sha256"]
        assert len(plan["geometry"]["points"]) == 9
        compile(plan["code"], "recipe", "exec")
        with pytest.raises(ValueError, match="Unavailable"):
            s.dispatch(
                "run", dict(ticket=plan["ticket"], geometry=plan["geometry"]["sha256"])
            )
    invalid_cases: list[Data] = [
        dict(source=dict(req["source"], seed=43)),
        dict(pressure=1),
        dict(engine="XTB"),
        dict(form="ammonium"),
        dict(review_id="old"),
        dict(duration=0.13),
        dict(extra="no"),
    ]
    for invalid in invalid_cases:
        with pytest.raises(ValueError):
            s.dispatch("review-solution", dict(req, **invalid))
    assert not s.runs


@pytest.mark.parametrize("engine", ["OpenMM", "GROMACS"])
def test_real_orthorhombic_acetate(tmp_path: Path, engine: str) -> None:
    for module in ("rdkit", "openmm", "openff.toolkit", "openff.interchange", "MDAnalysis"):
        pytest.importorskip(module)
    if engine == "GROMACS" and not shutil.which("gmx"):
        pytest.skip("Optional GROMACS")
    s = Session(tmp_path, None, True)
    req = request_for(s, dict(smiles="CC(=O)O", seed=42))
    req.update(engine=engine)
    plan = s.dispatch("review-solution", req)
    job = dict(ticket=plan["ticket"], geometry=plan["geometry"]["sha256"])
    with pytest.raises(ValueError, match="geometry"):
        s.dispatch("run", dict(job, geometry="changed"))
    try:
        run = s.dispatch("run", job)
        s.runs[run["id"]].result()
        receipt = s.dispatch("reopen", run)
        with pytest.raises(ValueError):
            s.dispatch("run", job)
    finally:
        s.pool.shutdown()
    result = receipt["results"]
    assert (result["waters"], result["atoms"], result["sodium"], result["chloride"]) == (
        547,
        1651,
        2,
        1,
    )
    assert result["times"] == pytest.approx([0, 0.05, 0.1])
    assert abs(receipt["provenance"]["net_charge_e"]) < 1e-10
    assert (
        receipt["provenance"]["parameters"]["field_sha256"]
        == recipe().settings["field_sha256"]
    )
    assert receipt["provenance"]["parameters"]["model"]["formula"] == "C2H3O2-"
    root = tmp_path / run["id"] / "engine"
    if engine == "OpenMM":
        from MDAnalysis.coordinates.DCD import DCDReader  # type: ignore[import-untyped]

        reader = DCDReader(str(root / "trajectory.dcd"))
    else:
        from MDAnalysis.coordinates.TRR import TRRReader  # type: ignore[import-untyped]

        reader = TRRReader(str(root / "run.trr"))
        checks = receipt["provenance"]["endpoint_checks"]
        assert len(checks) == 2 and max(c["force_rms_kJ_mol_nm"] for c in checks) <= 0.1
    with reader:
        for frame in reader:
            assert frame.dimensions[:3] * 0.1 == pytest.approx(
                [2.40079982369, 2.40079982369, 2.88095978842], abs=1e-6
            )
    result["sodium"] = 1
    with pytest.raises(ValueError, match="receipt"):
        _check_shapes(receipt)
