"""The forecast is fast, grows with the work and stays near times that were measured."""

import time
from dataclasses import replace
from typing import Any

import pytest

from kidepolku import Study
from kidepolku._estimate import FACTOR, estimate
from kidepolku._setup import Setup

np = pytest.importorskip("numpy")
ENGINES = ("LAMMPS", "OpenMM", "GROMACS")


def water(count: int = 700, **words: Any) -> Setup:
    box = (count / 32.9) ** (1 / 3)
    text = (
        f"study: simulation\nmolecule w: {count}\n  model: TIP3P\nbox: {box:.4f} nm\n"
        "cutoff: 0.9 nm\ntemperature: 300 K\nensemble: NPT\npressure: 1 bar\ntime: 20 ps\n"
        "minimize: 100\n"
    )
    return Study.parse(text).setup()


@pytest.mark.parametrize("engine", ENGINES)
def test_more_work_takes_longer(engine: str) -> None:
    setup = water()
    base = estimate(setup, engine)
    assert (base.engine, base.atoms, base.steps) == (engine, 2100, 10_000)
    longer = replace(setup, stages=(replace(setup.stages[0], steps=20_000),))
    assert 1.4 < estimate(longer, engine).seconds / base.seconds <= 2
    wider = replace(setup, interactions=replace(setup.interactions, cutoff=1.2))
    assert estimate(wider, engine).seconds > base.seconds
    four = estimate(setup, engine, cores=4)
    assert base.seconds / 4 < four.seconds < base.seconds
    assert estimate(replace(setup, cores=4), engine) == four
    kind, count = setup.contents[0]
    a, b, c = (2.1544 * side for side in setup.box)
    large = replace(setup, contents=((kind, 10 * count),), box=(a, b, c))
    assert 5 < estimate(large, engine).seconds / base.seconds < 12
    assert estimate(large, engine).memory_mb > base.memory_mb > 50


# Processor seconds of complete runs without the check of the starting energy, measured on
# 27 December 2026. The docstring of the module names the machine and the versions.
MEASURED = [
    ("GROMACS", 666, 900, 1.27),
    ("GROMACS", 2666, 720, 3.54),
    ("GROMACS", 8333, 300, 4.54),
    ("LAMMPS", 666, 900, 7.61),
    ("LAMMPS", 2666, 240, 8.38),
    ("LAMMPS", 8333, 100, 11.88),
    ("OpenMM", 666, 900, 7.83),
    ("OpenMM", 2666, 240, 8.51),
    ("OpenMM", 8333, 100, 11.96),
]


@pytest.mark.parametrize("engine, count, steps, seconds", MEASURED)
def test_forecast_is_near_the_measured_times(
    engine: str, count: int, steps: int, seconds: float
) -> None:
    setup = water()
    kind, first = setup.contents[0]
    side = (count / 32.9) ** (1 / 3)
    stage = replace(setup.stages[0], steps=steps)
    setup = replace(
        setup, contents=((kind, count),), box=(side,) * 3, stages=(stage,),
        stride=steps, frame_stride=steps, minimize=0,
    )  # fmt: skip
    check = 450e-6 * setup.atoms
    assert estimate(setup, engine).seconds - check == pytest.approx(seconds, rel=0.35)
    assert first == 700 and FACTOR == 3


def test_forecast_is_fast() -> None:
    setup = water()
    begin = time.perf_counter()
    for engine in ENGINES:
        estimate(setup, engine)
    assert time.perf_counter() - begin < 0.05
