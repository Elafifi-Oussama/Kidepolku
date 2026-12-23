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
