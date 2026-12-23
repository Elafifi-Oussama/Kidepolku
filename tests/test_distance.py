"""Signed distance pull against a scalar finite difference."""

import json
import shutil
from pathlib import Path

import pytest

from kidepolku import GROMACS, kJ_per_mol, nm


@pytest.mark.parametrize("x", [0.2, 0.3, 0.5])
def test_pull(tmp_path: Path, x: float) -> None:
    if not shutil.which("gmx"):
        pytest.skip("Requires GROMACS")
    result = GROMACS(directory=tmp_path).restrain_distance(
        separation=x * nm, target=0.3 * nm, spring=100 * kJ_per_mol / nm**2
    )

    def energy(r: float) -> float:
        return 50 * (r - 0.3) ** 2

    h = 1e-5
    gradient = (energy(x + h) - energy(x - h)) / (2 * h)
    assert result.energy.value == pytest.approx(energy(x), abs=1e-5)
    assert result.distance.to(nm).value == pytest.approx(x)
    a, b = result.forces_x
    assert a.to(kJ_per_mol / nm).value == pytest.approx(gradient, abs=1e-5)
    assert b.to(kJ_per_mol / nm).value == pytest.approx(-gradient, abs=1e-5)
    assert "run.trr" in json.loads((tmp_path / "provenance.json").read_text())["sha256"]
    print(x, result.energy, a, b, abs(gradient - a.value))


def test_invalid_pull(tmp_path: Path) -> None:
    for x, k in [(0, 1), (0.2, 0), (0.2, -1), (1, 10)]:
        with pytest.raises(ValueError):
            GROMACS(directory=tmp_path).restrain_distance(
                separation=x * nm, target=0.3 * nm, spring=k * kJ_per_mol / nm**2
            )
    assert not list(tmp_path.iterdir())
