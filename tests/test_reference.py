"""Regression against stored Monte Carlo references. A wrong physical result fails here.

The references come from developer/validation/ljts_mc.c with eight seeds of 200,000 sweeps
for the same 216 atoms. The limits are five standard errors of four short runs, taken from
the seed scatter of the full campaign in docs/MVP_VALIDATION.md.
"""

import statistics as st
import tempfile
from functools import cache
from pathlib import Path
from typing import Any

import pytest
from test_fluid import INSTALLED, each_engine

from kidepolku import Study
from kidepolku.study import StudyResult

ARGON: dict[str, Any] = dict(
    substance="argon", density="1.35 g/cm3", temperature="85 K", time="60 ps"
)
METHANE: dict[str, Any] = dict(
    substance="methane", density="0.38 g/cm3", temperature="140 K", time="100 ps",
    ensemble="NPT", pressure="10 MPa",
)  # fmt: skip


@cache
def runs(engine: str, state: str) -> tuple[StudyResult, ...]:
    """Run four seeds once and share them between the observables."""
    words = {"argon": ARGON, "methane": METHANE}[state]
    with tempfile.TemporaryDirectory() as folder:
        return tuple(
            Study(study="fluid", engine=engine, seed=seed, **words).run(output=folder)[0]
            for seed in (11, 12, 13, 14)
        )


@each_engine
@pytest.mark.parametrize(
    "state, name, reference, limit",
    [
        ("argon", "potential energy per mole", -4.9599, 0.012),
        ("argon", "pressure", 9.697, 3.1),
        ("methane", "density", 0.39033, 0.007),
    ],
    ids=["argon-energy", "argon-pressure", "methane-density"],
)
def test_against_monte_carlo(
    engine: str, state: str, name: str, reference: float, limit: float
) -> None:
    values = [r[name].value for r in runs(engine, state)]
    assert st.fmean(values) == pytest.approx(reference, abs=limit)


@each_engine
def test_output_stays_small(engine: str, tmp_path: Path) -> None:
    """The first route kept every step and wrote 420 MB for 100 ps with GROMACS."""
    study = Study(study="fluid", engine=engine, **{**ARGON, "time": "20 ps"})
    (result,) = study.run(output=tmp_path)
    size = sum(p.stat().st_size for p in result.directory.rglob("*") if p.is_file())
    assert size < 6e6, f"{engine} wrote {size / 1e6:.1f} MB"


def test_all_engines_are_covered() -> None:
    assert set(INSTALLED) == {"LAMMPS", "OpenMM", "GROMACS"}
