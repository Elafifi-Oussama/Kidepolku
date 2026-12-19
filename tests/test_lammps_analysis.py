import math
from pathlib import Path

import pytest

from kidepolku import K, Pa, kJ_per_mol
from kidepolku.lammps.analysis import summarize
from kidepolku.lammps.parse import Thermo, parse_thermo


def series(n: int) -> tuple[Thermo, ...]:
    return tuple(
        Thermo(i, i * K, i * Pa, i * kJ_per_mol, i * kJ_per_mol, 2 * i * kJ_per_mol)
        for i in range(n + 1)
    )


def test_blocks() -> None:
    sampling, results = summarize(
        series(100), thermo_every=1, equilibration_fraction=0.2, block_size=10
    )
    assert (
        sampling.first_step,
        sampling.last_step,
        sampling.samples,
        sampling.complete_blocks,
    ) == (21, 100, 80, 8)
    assert results[0].value == 60.5 * K
    assert results[1].value == 60.5 * Pa
    assert results[4].value == 121 * kJ_per_mol
    # Block means are 25.5, 35.5, ..., 95.5 with sample variance 600.
    assert results[0].uncertainty and results[0].uncertainty.to(K).value == pytest.approx(
        math.sqrt(600 / 8)
    )
    assert results[4].uncertainty and results[4].uncertainty.value == pytest.approx(
        2 * math.sqrt(600 / 8)
    )


def test_tail() -> None:
    rows = series(107)
    sampling, results = summarize(
        (*rows[::2], rows[-1]), thermo_every=2, equilibration_fraction=0, block_size=10
    )
    assert sampling.excluded_tail == 4 and results[0].value == 51 * K


def test_too_short() -> None:
    rows = parse_thermo(Path(__file__).parent / "fixtures/lammps/log.lammps")
    with pytest.warns(RuntimeWarning, match="Too few"):
        sampling, results = summarize(
            rows, thermo_every=1, equilibration_fraction=0.2, block_size=20
        )
    assert sampling.samples == 2 and sampling.warnings
    assert all(r.uncertainty is None and not r.check().ok for r in results)
    with pytest.warns(RuntimeWarning, match="Too few"):
        sampling, results = summarize(
            series(1), thermo_every=10, equilibration_fraction=0.2, block_size=2
        )
    assert results[0].value == 1 * K


def test_degenerate_blocks() -> None:
    rows = series(100)
    constant = tuple(
        Thermo(
            r.step, 1 * K, r.pressure, r.potential_energy, r.kinetic_energy, r.total_energy
        )
        for r in rows
    )
    with pytest.warns(RuntimeWarning, match="Identical"):
        _, results = summarize(
            constant, thermo_every=1, equilibration_fraction=0, block_size=10
        )
    assert results[0].uncertainty is None
