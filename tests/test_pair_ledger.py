"""Original synthetic mixed sites, Apache-2.0. No production parameters."""

import json
from hashlib import sha256
from pathlib import Path

import pytest

from kidepolku import Topology, e, kJ_per_mol, nm

root = Path(__file__).parent / "fixtures/topology"
t = Topology.read(root / "linear4.json")
source = root / "pairs.json"


def test_six_pairs() -> None:
    report = t.audit_pairs(source)
    assert report.provenance["parameters_sha256"] == sha256(source.read_bytes()).hexdigest()
    assert {
        p.ids for p in report.pairs if p.charge_product.value == p.epsilon.value == 0
    } == {(31, 7), (7, 92), (92, 14), (31, 92), (7, 14)}
    p = report.one_four
    assert p.ids == (31, 14) and p.sigma == 0.375 * nm
    assert p.epsilon == 0.25 * kJ_per_mol and p.charge_product == 0.25 * e**2
    assert (p.lj_scale, p.electrostatic_scale) == (0.5, 0.8)


def test_openmm_exceptions() -> None:
    mm = pytest.importorskip("openmm")
    f = mm.NonbondedForce()
    for q, s, eps in [
        (0.5, 0.25, 0.25),
        (-0.25, 0.3, 0.36),
        (0.125, 0.4, 0.64),
        (0.625, 0.5, 1),
    ]:
        f.addParticle(q, s, eps)
    f.createExceptionsFromBonds([(0, 1), (1, 2), (2, 3)], 0.8, 0.5)
    assert f.getNumExceptions() == 6
    pairs = {p.ids: p for p in t.audit_pairs(source).pairs}
    for idx in range(6):
        i, j, q, s, eps = f.getExceptionParameters(idx)
        p = pairs.pop((t.chain[min(i, j)], t.chain[max(i, j)]))
        assert p.charge_product.value == q.value_in_unit(mm.unit.elementary_charge**2)
        assert p.epsilon.value == eps.value_in_unit(mm.unit.kilojoule_per_mole)
        if p.lj_scale:
            assert s.value_in_unit(mm.unit.nanometer) == p.sigma.value
    assert not pairs


@pytest.mark.parametrize(
    "bad", ["lost", "reversed", "missing", "wrong", "scale", "unit", "id", "hash", "rule"]
)
def test_damage(tmp_path: Path, bad: str) -> None:
    d = json.loads(source.read_text())
    rows = d["exceptions"]
    if bad == "lost":
        rows.pop()
    elif bad == "reversed":
        rows[0]["pair"] = [14, 31]
    elif bad == "missing":
        del d["scale14"]["lj"]
    elif bad == "wrong":
        rows[0]["electrostatic"] = 0.5
    elif bad == "scale":
        rows[-1]["lj"] = True
    elif bad == "unit":
        d["sites"][0]["sigma"][1] = "angstrom"
    elif bad == "id":
        d["sites"][0]["id"] = 7
    elif bad == "hash":
        d["topology_sha256"] = "0" * 64
    else:
        d["mixing"] = "unknown"
    path = tmp_path / "pairs.json"
    path.write_text(json.dumps(d))
    with pytest.raises(ValueError):
        t.audit_pairs(path)
