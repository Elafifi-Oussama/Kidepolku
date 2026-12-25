"""Fluid studies in Studio: reviewed once, run once, reopened by number."""

import json
import shutil
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import pytest

from kidepolku.studio._fluids import FluidStudies

WORDS = dict(
    substance="argon",
    atoms="216",
    density="1.35 g/cm3",
    temperature="85 K",
    time="2 ps",
    engine="LAMMPS",
)
needs_lammps = pytest.mark.skipif(not shutil.which("lmp"), reason="LAMMPS is not installed")


def wait(studio: FluidStudies, job: Any, pool: ThreadPoolExecutor) -> dict[str, Any]:
    for _ in range(600):
        data = studio.dispatch("fluid-result", job, pool)
        if not data.get("running"):
            return data
        time.sleep(0.05)
    raise AssertionError("The study did not finish")


@pytest.mark.parametrize(
    "action, data",
    [
        ("fluid-options", {"x": 1}),
        ("fluid-review", {}),
        ("fluid-review", {"words": {**WORDS, "output": "/tmp"}}),
        ("fluid-review", {"words": {**WORDS, "atoms": 216}}),
        ("fluid-review", {"words": {**WORDS, "time": "1" * 61}}),
        ("fluid-review", {"words": {**WORDS, "temperature": "85 K\nengine: GROMACS"}}),
        ("fluid-run", {"ticket": "0" * 32}),
        ("fluid-run", {"ticket": ["x"]}),
        ("fluid-result", {"job": "nope"}),
        ("fluid-stop", {"job": {}}),
        ("fluid-open", {"id": "../001"}),
        ("fluid-open", {"id": "001/../../etc"}),
        ("fluid-open", {"id": 1}),
        ("fluid-open", {"id": "001"}),
        ("fluid-else", {}),
    ],
)
def test_untrusted_requests(action: str, data: dict[str, Any], tmp_path: Path) -> None:
    with ThreadPoolExecutor(1) as pool, pytest.raises(ValueError):
        FluidStudies(tmp_path).dispatch(action, data, pool)
    assert not list(tmp_path.iterdir())


@needs_lammps
def test_review_run_reopen(tmp_path: Path) -> None:
    studio = FluidStudies(tmp_path)
    with ThreadPoolExecutor(1) as pool:
        review = studio.dispatch("fluid-review", {"words": WORDS}, pool)
        assert review["engines"] == ("LAMMPS",) and review["steps"] == 1000
        job = studio.dispatch("fluid-run", {"ticket": review["ticket"]}, pool)
        with pytest.raises(ValueError, match="Check this study again"):
            studio.dispatch("fluid-run", {"ticket": review["ticket"]}, pool)
        data = wait(studio, job, pool)
        assert not studio.active
        json.dumps(data, allow_nan=False)
        plot = data["plots"]["LAMMPS"]["series"]
        assert (
            len(plot["columns"]["temperature_K"]) == 101 and plot["samples_per_point"] == 1
        )
        # A later session finds the study by its number alone.
        later = FluidStudies(tmp_path)
        (saved,) = later.dispatch("fluid-options", {}, pool)["saved"]
        again = later.dispatch("fluid-open", {"id": saved["id"]}, pool)
        assert again["results"] == data["results"] and again["words"] == data["words"]
        # A link that leaves the folder is never followed.
        (tmp_path / "fluids/002").symlink_to(tmp_path / "fluids/001")
        with pytest.raises(ValueError):
            later.dispatch("fluid-open", {"id": "002"}, pool)
        assert len(later.dispatch("fluid-options", {}, pool)["saved"]) == 1


@needs_lammps
def test_stop(tmp_path: Path) -> None:
    studio = FluidStudies(tmp_path)
    with ThreadPoolExecutor(1) as pool:
        words = {**WORDS, "time": "100000 ps"}
        ticket = studio.dispatch("fluid-review", {"words": words}, pool)["ticket"]
        job = studio.dispatch("fluid-run", {"ticket": ticket}, pool)
        time.sleep(1)
        assert studio.active
        studio.dispatch("fluid-stop", job, pool)
        assert wait(studio, job, pool)["stopped"]
        assert studio.dispatch("fluid-options", {}, pool)["saved"] == []
