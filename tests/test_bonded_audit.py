"""Scalar derivatives and a separate OpenMM Reference four-site fixture."""

import math
from dataclasses import replace
from pathlib import Path

import pytest

from kidepolku import Topology, Unit, kJ_per_mol, nm, one, rad

t = Topology.read(Path(__file__).parent / "fixtures/topology/linear4.json")
cases = [
    (2, 0.2, nm, 1.5, 60.0),
    (3, math.pi / 2, rad, 22.5 * (math.pi / 2 - 1.75) ** 2, 45 * (math.pi / 2 - 1.75)),
    (4, math.pi / 2, rad, 2.5 * (1 - math.sin(0.25)), 7.5 * math.cos(0.25)),
]


@pytest.mark.parametrize(("size", "x", "unit", "energy", "grad"), cases)
def test_audit(size: int, x: float, unit: Unit, energy: float, grad: float) -> None:
    ids = t.chain[:size]
    result = t.audit_term(ids, at=x * unit)
    assert result.provenance["source_sha256"] == t.source_sha256
    assert result.energy.to(kJ_per_mol).value == pytest.approx(energy, abs=1e-12)
    assert result.gradient.unit == kJ_per_mol / unit
    assert result.gradient.value == pytest.approx(grad, abs=1e-12)
    for h in (1e-5, 5e-6):
        values = [t.audit_term(ids, at=(x + d) * unit).energy.value for d in (h, -h)]
        assert (values[0] - values[1]) / (2 * h) == pytest.approx(grad, abs=1e-8)


def test_openmm_reference() -> None:
    mm = pytest.importorskip("openmm")
    system = mm.System()
    for _ in range(4):
        system.addParticle(1)
    bond = mm.HarmonicBondForce()
    bond.addBond(0, 1, 0.15, 1200.0)
    angle = mm.HarmonicAngleForce()
    angle.addAngle(0, 1, 2, 1.75, 45.0)
    torsion = mm.PeriodicTorsionForce()
    torsion.addTorsion(0, 1, 2, 3, 3, 0.25, 2.5)
    for group, f in enumerate((bond, angle, torsion)):
        f.setForceGroup(group)
        system.addForce(f)
    context = mm.Context(
        system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference")
    )
    context.setPositions([(0, 0.2, 0), (0, 0, 0), (0.2, 0, 0), (0.2, 0, 0.2)])
    for i, (size, x, unit, _, _) in enumerate(cases):
        ref = (
            context.getState(getEnergy=True, groups={i})
            .getPotentialEnergy()
            .value_in_unit(mm.unit.kilojoule_per_mole)
        )
        assert t.audit_term(t.chain[:size], at=x * unit).energy.value == pytest.approx(
            ref, abs=1e-10
        )


def test_guards() -> None:
    for size, x in [
        (3, 1 * one),
        (3, 90 * rad),
        (2, 0 * nm),
        (2, 1 * rad),
        (4, 1 * nm),
        (1, 1 * nm),
    ]:
        with pytest.raises(ValueError):
            t.audit_term(t.chain[:size], at=x)
    bad = replace(t, torsions=(replace(t.torsions[0], form="improper"),))
    with pytest.raises(ValueError, match="functional form"):
        bad.audit_term(t.chain, at=1 * rad)
