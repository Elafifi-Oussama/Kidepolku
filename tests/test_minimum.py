"""Non-isotropic one-site trap with a known gradient, on OpenMM Reference."""

import math
from typing import Any

import pytest

from kidepolku import kJ_per_mol, nm
from kidepolku._minimum import _rms, minimize


def trap() -> Any:
    mm = pytest.importorskip("openmm")
    system = mm.System()
    system.addParticle(12)
    force = mm.CustomExternalForce("0.5*(100*x*x+200*y*y+300*z*z)")
    force.addParticle(0, [])
    system.addForce(force)
    context = mm.Context(
        system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference")
    )
    context.setPositions([(0.1, 0.2, 0.3)])
    return context


@pytest.mark.parametrize(
    ("cap", "status"), [(1, "iteration_cap"), (100, "converged_by_force_rms")]
)
def test_stop(cap: int, status: str) -> None:
    context = trap()
    report = minimize(context, cap=cap, tolerance=0.0001 * kJ_per_mol / nm)
    x, y, z = (
        context.getState(getPositions=True)
        .getPositions()
        .value_in_unit(pytest.importorskip("openmm").unit.nanometer)[0]
    )
    expected = math.sqrt(((100 * x) ** 2 + (200 * y) ** 2 + (300 * z) ** 2) / 3)
    assert report.force_rms.value == pytest.approx(expected, abs=1e-12)
    assert report.status == status
    assert (report.force_rms <= report.tolerance) == (cap == 100)
    assert report.passes[0] <= cap
    assert report.objective_rms == report.force_rms
    assert report.record()["status"] == status
    print(report)


def test_reject() -> None:
    assert _rms((3.0, 4.0, 0.0, 0.0, 0.0, 0.0), 2).value == pytest.approx(5 / math.sqrt(6))
    with pytest.raises(ValueError):
        _rms((0.0,), 1)
    with pytest.raises(ValueError):
        minimize(None, cap=0, tolerance=1 * kJ_per_mol / nm)
    with pytest.raises(ValueError):
        minimize(None, cap=2, tolerance=1 * nm)
