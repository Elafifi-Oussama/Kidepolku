"""Explicit graph path counts and planted untyped terms on neutral S-butanol."""

import hashlib
import json
from collections import Counter
from pathlib import Path

import pytest

from kidepolku.bio import Ligand
from kidepolku.bio._assignment import FIELD, _coverage, _model

SDF = Path(__file__).parent / "fixtures" / "ligand" / "butanol.sdf"


def test_assignment(tmp_path: Path) -> None:
    pytest.importorskip("openff.toolkit")
    charges = Ligand.review_sdf(SDF).charges(
        method="Gasteiger", directory=tmp_path / "charges"
    )
    result = charges.parameterize(force_field=FIELD, directory=tmp_path / "ledger")
    assert result.counts == {"vdW": 15, "Bonds": 14, "Angles": 25, "ProperTorsions": 30}
    raw = (result.directory / "ledger.json").read_bytes()
    assert hashlib.sha256(raw).hexdigest() == result.ledger_sha256
    data = json.loads(raw)
    assert data["charges_e"] == [x.value for x in charges.values]
    assert Counter((r["vdW"], r["electrostatics"]) for r in data["pairs"]) == {
        (0, 0): 39,
        (0.5, 0.8333333333): 30,
        (1, 1): 36,
    }
    assert [r["maps"] for r in data["terms"]["vdW"]] == [[n] for n in range(1, 16)]
    print(data["terms"]["vdW"][0])
    (charges.directory / "charges.csv").write_bytes(b"changed")
    with pytest.raises(ValueError, match="CSV"):
        charges.parameterize(force_field=FIELD)


def test_untyped_site() -> None:
    pytest.importorskip("openff.toolkit")
    graph = Ligand.review_sdf(SDF)
    mol, ff = _model(graph)
    for name in ["vdW", "Bonds", "Angles", "ProperTorsions"]:
        labels = ff.label_molecules(mol.to_topology())[0]
        del labels[name][next(iter(labels[name]))]
        with pytest.raises(ValueError, match="Untyped"):
            _coverage(graph, labels)


def test_independent_energy_forces(tmp_path: Path) -> None:
    pytest.importorskip("openff.interchange")
    from kidepolku import OpenMM, kJ_per_mol, nm

    graph = Ligand.review_sdf(SDF)
    charges = graph.charges(method="Gasteiger", directory=tmp_path / "q")
    shape = graph.conformer(seed=42, directory=tmp_path / "geo")
    model = charges.parameterize(force_field=FIELD, directory=tmp_path / "model")
    expected = json.loads(SDF.with_name("reference.json").read_text())
    assert expected["sha256"][1:] == [shape.sdf_sha256, charges.csv_sha256]
    result = OpenMM(tmp_path / "point").isolated_ligand(model, shape)
    assert result.atom_maps == graph.atom_maps
    delta = abs(result.energy.to(kJ_per_mol).value - expected["energy_kJ_mol"])
    largest = max(
        abs(x.to(kJ_per_mol / nm).value - y)
        for row, ref in zip(result.forces, expected["forces_kJ_mol_nm"], strict=True)
        for x, y in zip(row, ref, strict=True)
    )
    print(result.energy, delta, largest)
    assert delta < 1e-6 and largest < 1e-4
    assert (result.directory / "system.xml").is_file()
    (model.directory / "ledger.json").write_bytes(b"wrong")
    with pytest.raises(ValueError, match="ledger"):
        OpenMM(tmp_path / "broken").isolated_ligand(model, shape)
    (shape.directory / "conformer.sdf").write_bytes(b"wrong")
    with pytest.raises(ValueError, match="Geometry"):
        OpenMM(tmp_path / "broken").isolated_ligand(model, shape)
