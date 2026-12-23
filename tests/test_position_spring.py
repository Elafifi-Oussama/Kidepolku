"""Independent 1/2 k dx², finite difference and nearest-image controls."""

import hashlib
import json
from pathlib import Path

import pytest

from kidepolku import Atom, Box, OpenMM, Quantity, angstrom, g_per_mol, kJ_per_mol, nm
from kidepolku._restraint import SpringReading

K = 100 * kJ_per_mol / nm**2


def point(path: Path, x: float, k: Quantity = K, side: float = 2) -> SpringReading:
    return OpenMM(path).restrain_position(
        Atom("Ar", (x * nm, 0.2 * nm, 0.3 * nm), mass=39.948 * g_per_mol),
        reference=(1 * angstrom, 0.2 * nm, 0.3 * nm),
        spring=k,
        box=Box.cubic(side * nm),
    )


@pytest.mark.parametrize(
    ("x", "side", "dx"),
    [(1.9, 2, -0.2), (-0.1, 2, -0.2), (0.1, 2, 0), (0.3, 2, 0.2), (1.9, 3, -1.2)],
)
def test_periodic(tmp_path: Path, x: float, side: float, dx: float) -> None:
    pytest.importorskip("openmm")
    result = point(tmp_path / "main", x, side=side)
    assert result.energy.to(kJ_per_mol).value == pytest.approx(50 * dx**2, abs=1e-11)
    fx, fy, fz = result.forces[0]
    assert fx.to(kJ_per_mol / nm).value == pytest.approx(-100 * dx, abs=1e-11)
    assert fy.value == fz.value == 0
    h = 1e-5
    gradient = (
        point(tmp_path / "plus", x + h, side=side).energy
        - point(tmp_path / "minus", x - h, side=side).energy
    ) / (2 * h * nm)
    assert fx.value == pytest.approx(-gradient.value, abs=1e-7)
    data = json.loads((result.directory / "provenance.json").read_text())
    for name in ["system.xml", "state.xml"]:
        assert (
            data["sha256"][name]
            == hashlib.sha256((result.directory / name).read_bytes()).hexdigest()
        )
    print(x, side, result.energy, fx, abs(fx.value + gradient.value))


def test_invalid(tmp_path: Path) -> None:
    for x, k in [(1.1, K), (0.2, 0 * K), (0.2, 1 * nm)]:
        with pytest.raises(ValueError):
            point(tmp_path, x, k)
    assert not list(tmp_path.iterdir())
