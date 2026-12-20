"""FH2 references use a Cartesian stencil, independent of the radial polynomial."""

from dataclasses import replace
from decimal import Decimal as D
from decimal import localcontext
from typing import Any

import pytest

from kidepolku import (
    FeynmanHibbsLennardJones,
    K,
    LennardJones,
    UnitError,
    angstrom,
    fs,
    g_per_mol,
    kJ_per_mol,
    nm,
)


def argon(t: int = 85) -> FeynmanHibbsLennardJones:
    return FeynmanHibbsLennardJones.for_substance("argon", temperature=t * K, order=2)


def reference(t: int, x: str) -> tuple[float, float]:
    """Six-neighbour Laplacian at (r,0,0), then a centered energy difference."""
    with localcontext() as ctx:
        ctx.prec = 85
        h = D("1e-14")
        sigma = D("0.3405")
        pi = D("3.1415926535897932384626433832795028841971693993751")
        mu = D("0.039948") / (2 * D("6.02214076e23"))
        variance = (D("6.62607015e-34") / (2 * pi)) ** 2 / (12 * D("1.380649e-23") * t * mu)

        def lj(r: D, y: D = D(0)) -> D:
            radius = (r * r + y * y).sqrt()
            return 4 * D("0.996") * ((sigma / radius) ** 12 - (sigma / radius) ** 6)

        def effective(r: D) -> D:
            laplacian = (lj(r + h) + lj(r - h) + 4 * lj(r, h) - 6 * lj(r)) / (
                h * D("1e-9")
            ) ** 2
            return lj(r) + variance * laplacian / 2

        r = D(x) * sigma
        return float(effective(r) - effective(D("2.5") * sigma)), float(
            (effective(r - h) - effective(r + h)) / (2 * h)
        )


@pytest.mark.parametrize("temperature", [40, 85, 200])
@pytest.mark.parametrize("x", ["0.93", "1", "1.12", "1.36", "2.3"])
def test_reference_and_gradient(temperature: int, x: str) -> None:
    fh = argon(temperature)
    r = float(x) * fh.sigma
    energy, force = reference(temperature, x)
    assert fh.pair_energy(r).to(kJ_per_mol).value == pytest.approx(energy, abs=1e-12)
    actual = fh.pair_force(r).to(kJ_per_mol / nm).value
    assert actual == pytest.approx(force, abs=1e-10)
    h = 1e-6 * nm
    fd = (fh.pair_energy(r - h) - fh.pair_energy(r + h)) / (2 * h)
    assert fd.to(kJ_per_mol / nm).value == pytest.approx(actual, rel=1e-8, abs=1e-9)


def test_minimum_and_truncation() -> None:
    fh = argon()
    # Root of the independent reference gradient at 85 K.
    r = 0.3827841762444096 * nm
    assert abs(fh.pair_force(r).value) < 1e-11
    assert fh.pair_force(r - 1e-4 * nm).value > 0 > fh.pair_force(r + 1e-4 * nm).value
    assert fh.pair_energy(r).value == pytest.approx(-0.9739807413715514, abs=1e-13)
    raw = fh.with_parameters(shift=False)
    assert raw.pair_force(r) == fh.pair_force(r)
    assert raw.pair_energy(r) != fh.pair_energy(r)
    for model in (raw, fh):
        for distance in (model.cutoff, model.cutoff + 1 * nm):
            assert (
                model.pair_energy(distance).value == model.pair_force(distance).value == 0
            )
    assert abs(fh.pair_energy(fh.cutoff - 1e-9 * nm).value) < 1e-9


@pytest.mark.parametrize("variable", ["mass", "temperature"])
def test_classical_limit(variable: str) -> None:
    classical = LennardJones.for_substance("argon")
    fh = argon()
    for r in (fh.sigma, 1.3 * fh.sigma, 2 * fh.sigma):
        for method in ("pair_energy", "pair_force"):
            target = getattr(classical, method)(r).value
            for factor in (1, 10, 10**10):
                large = (
                    fh.with_parameters(reduced_mass=fh.reduced_mass * factor)
                    if variable == "mass"
                    else fh.with_parameters(temperature=fh.temperature * factor)
                )
                assert getattr(large, method)(r).value - target == pytest.approx(
                    (getattr(fh, method)(r).value - target) / factor, abs=1e-12
                )
            assert getattr(large, method)(r).value == pytest.approx(target, abs=1e-9)


@pytest.mark.parametrize(
    "changes",
    [
        dict(order=1),
        dict(order=4),
        dict(order=2.0),
        dict(order=True),
        dict(temperature=1 * K),
        dict(temperature=0 * K),
        dict(temperature=2 * fs),
        dict(reduced_mass=0.1 * g_per_mol),
        dict(reduced_mass=-1 * g_per_mol),
        dict(reduced_mass=1 * nm),
        dict(cutoff=0.25 * nm),
        dict(shift=1),
    ],
)
def test_regime_rejection(changes: dict[str, Any]) -> None:
    with pytest.raises(ValueError):
        argon().with_parameters(**changes)


def test_parameters_and_sources() -> None:
    fh = argon()
    manual = FeynmanHibbsLennardJones(
        0.996 * kJ_per_mol, 3.405 * angstrom, fh.cutoff, 85 * K, 19.974 * g_per_mol
    )
    assert manual == fh and manual.preset is None and "User-specified" in manual.source
    assert "10.1063/1.1763936" in fh.source and "10.1021/acs.jpca.6b01926" in fh.source
    assert fh.coefficient.to(nm**2).value == pytest.approx(1.1904871962023878e-5, rel=1e-14)
    assert fh.parameters["order"] == 2 and fh.overrides == {}
    variant = fh.with_parameters(cutoff=9 * angstrom)
    assert variant.overrides == {"cutoff": 0.9 * nm} and variant.source == fh.source
    assert replace(variant, cutoff=fh.cutoff).overrides == {}
    assert variant == FeynmanHibbsLennardJones.for_substance(
        "argon", temperature=85 * K, cutoff=0.9 * nm
    )
    with pytest.raises(ValueError, match="argon"):
        FeynmanHibbsLennardJones.for_substance("unknown", temperature=85 * K)
    with pytest.raises(UnitError):
        fh.pair_energy(1 * K)
    with pytest.raises(ValueError, match="core"):
        fh.pair_force(0.6 * fh.sigma)
