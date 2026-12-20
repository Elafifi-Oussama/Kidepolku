"""Numerical checks against the owner-supplied table, independent of LAMMPS."""

import hashlib

import pytest

from kidepolku import K, NeonHellmann2021, UnitError, angstrom, kJ_per_mol, nm
from kidepolku.neon import _parse


@pytest.fixture(scope="module")
def model() -> NeonHellmann2021:
    return NeonHellmann2021.feynman_hibbs(temperature=30.26 * K)


def test_pinned_input(model: NeonHellmann2021) -> None:
    data = model.table.encode("ascii")
    assert len(data) == 4351509
    digest = "639dc514efc7b966239b6bc0a4b58b9a6831d95d11e40b646287c07b7acbabc5"
    assert hashlib.sha256(data).hexdigest() == digest
    assert digest in model.source and "10.5281/zenodo.22110423" in model.source
    assert "2.0.0-reviewer" in model.source
    assert model.parameters["points"] == 60000
    assert model.parameters["temperature"] == 30.26 * K
    with pytest.raises(ValueError, match="SHA-256"):
        _parse(data.replace(b"HELLMANN2021_FH2", b"HELLMANN2021_FH4"))
    with pytest.raises(ValueError, match="30.26"):
        NeonHellmann2021.feynman_hibbs(temperature=30.26001 * K)
    with pytest.raises(UnitError):
        NeonHellmann2021(30.26 * nm)
    with pytest.raises(UnitError):
        model.pair_energy(1 * K)


def test_grid_and_raw_derivative(model: NeonHellmann2021) -> None:
    # Independent energy-only five-point stencils, never straddling the branch join.
    rows = model.table.splitlines()[5:]
    assert len(rows) == 60000
    h = 14.1 / 59999
    u, f = [], []
    for i, line in enumerate(rows):
        n, radius, energy, force = map(float, line.split())
        assert n == i + 1 and abs(radius - (0.9 + i * h)) < 5.1e-12
        u.append(energy)
        f.append(force)
    errors = []
    for lo, hi in ((0, 1276), (1277, 59999)):
        for i in range(lo, hi + 1):
            if lo + 2 <= i <= hi - 2:
                fd = (-u[i - 2] + 8 * u[i - 1] - 8 * u[i + 1] + u[i + 2]) / (12 * h)
            else:
                sign = 1 if i < lo + 2 else -1
                fd = sum(
                    c * u[i + j * sign] for j, c in enumerate((25, -48, 36, -16, 3))
                ) / (12 * h * sign)
            errors.append(abs(fd - f[i]))
    print("Maximum raw force error (kcal/mol/angstrom)", max(errors))
    assert len(errors) == 60000 and max(errors) < 2e-6
    jump = (u[1276] - u[1277]) / h
    assert jump == pytest.approx(12287.337412, abs=1e-6)
    assert max(f[1276:1278]) < 1800
    for i in (1276, 1277):
        printed = float(rows[i].split()[1]) * angstrom
        assert model.pair_energy(printed).value == pytest.approx(u[i] * 4.184, rel=1e-11)
    # Compare sampled exact R nodes on both sides, including the endpoints.
    for i in (0, 1, 1276, 1277, 9479, 10000, 50000, 59998, 59999):
        r = (0.9 + i * h) * angstrom
        assert model.pair_energy(r).to(kJ_per_mol).value == pytest.approx(
            u[i] * 4.184, rel=1e-12, abs=1e-15
        )
        assert model.pair_force(r).to(kJ_per_mol / nm).value == pytest.approx(
            f[i] * 41.84, rel=1e-12, abs=1e-12
        )


@pytest.mark.parametrize("r", [0.899999, 1.2, 15.000001])
def test_no_extrapolation(model: NeonHellmann2021, r: float) -> None:
    with pytest.raises(ValueError, match="angstrom"):
        model.pair_energy(r * angstrom)
    with pytest.raises(ValueError, match="angstrom"):
        model.pair_force(r * angstrom)


def test_hermite_gradient_and_cutoff(model: NeonHellmann2021) -> None:
    for x in (0.95, 1.1998, 1.2002, 1.21, 2.52, 3.0, 3.1276, 3.2, 4.1, 13.5, 14.4, 14.999):
        r = x * angstrom
        delta = 1e-6 * angstrom
        fd = (model.pair_energy(r - delta) - model.pair_energy(r + delta)) / (2 * delta)
        force = model.pair_force(r).to(kJ_per_mol / nm).value
        assert fd.to(kJ_per_mol / nm).value == pytest.approx(force, rel=3e-9, abs=1e-8)
    assert model.pair_force(0.30 * nm).value > 0 > model.pair_force(0.32 * nm).value
    assert model.pair_energy(1.5 * nm).value == model.pair_force(15 * angstrom).value == 0
    assert abs(model.pair_energy(14.999 * angstrom).value) < 1e-12
    assert abs(model.pair_force(14.999 * angstrom).value) < 1e-8
