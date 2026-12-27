"""Mistakes that the energy of the starting structure does not show must stop a run."""

import json
import shutil
from dataclasses import replace
from pathlib import Path
from typing import Any

import pytest

from kidepolku import _md
from kidepolku._audit import SHAKE, check_masses, shaken
from kidepolku._reference import energies
from kidepolku._translate import translate
from kidepolku.study import Study

WATER = """study: simulation
molecule water: 216
  model: TIP3P
density: 0.997 g/cm3
cutoff: 0.9 nm
temperature: 300 K
minimize: 0
stage run: 0.04 ps
  ensemble: NVT
engine: all
"""
# Butane-like chain in its trans minimum. Its torsion starts with zero energy.
CHAIN = """study: simulation
molecule chain: 20
  atoms: name element x[nm] y[nm] z[nm] sigma[nm] epsilon[kJ/mol]
    A C 0 0 0 0.33 0.4
    B C 0.15 0 0 0.33 0.4
    C C 0.2 0.14 0 0.33 0.4
    D C 0.35 0.14 0 0.33 0.4
  bonds: length[nm] k[kJ/mol/nm2]
    A B 0.15 200000
    B C 0.14866 200000
    C D 0.15 200000
  angles: angle[deg] k[kJ/mol/rad2]
    A B C 109.65 400
    B C D 109.65 400
  dihedrals: n phase[deg] k[kJ/mol]
    A B C D 3 0 6
pairs14: 0.5 0.8333333333
box: 3 nm
cutoff: 0.9 nm
temperature: 300 K
minimize: 0
stage run: 0.04 ps
  ensemble: NVT
engine: all
"""
ENGINES = [
    pytest.param("OpenMM", id="OpenMM"),
    pytest.param(
        "LAMMPS", marks=pytest.mark.skipif(not shutil.which("lmp"), reason="LAMMPS")
    ),
    pytest.param(
        "GROMACS", marks=pytest.mark.skipif(not shutil.which("gmx"), reason="GROMACS")
    ),
]


def run(text: str, engine: str, folder: Path) -> _md.SimulationRun:
    pytest.importorskip("openmm")
    setup = Study.parse(text).setup()
    return _md.run(setup, engine, folder, exact=_md.reference(setup))


def plant(monkeypatch: pytest.MonkeyPatch, name: str, old: str, new: str) -> None:
    def wrong(*args: Any) -> Any:
        made = translate(*args)
        assert old in made.files[name]
        return replace(made, files={**made.files, name: made.files[name].replace(old, new)})

    monkeypatch.setattr("kidepolku._md.translate", wrong)


@pytest.mark.parametrize("engine", ENGINES)
def test_a_right_run_agrees_to_its_last_frame(engine: str, tmp_path: Path) -> None:
    end = run(WATER, engine, tmp_path).end
    assert end is not None and end.ok
    assert abs(end.engine - end.reference - end.expected) < 5
    assert json.loads((tmp_path / "verification-end.json").read_text())["step"] == 20


@pytest.mark.parametrize("engine", ENGINES)
def test_a_torsion_without_energy_at_the_start_is_missed(
    engine: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    setup = Study.parse(CHAIN).setup()
    assert energies(setup)["torsions"] < 0.02
    file, old, new = {
        "OpenMM": ("model.json", "6.0\n", "5.0\n"),
        "LAMMPS": ("system.data", "1 1.4340344 3 0 0", "1 1.2 3 0 0"),
        "GROMACS": ("system.top", " 9 0 6 3", " 9 0 5 3"),
    }[engine]
    if old not in translate(setup, engine).files[file]:
        old = next(
            x
            for x in translate(setup, engine).files[file].splitlines()
            if x.startswith("1 1.43")
        )
    plant(monkeypatch, file, old, new)
    with pytest.raises(ValueError, match="torsions of a shaken structure"):
        run(CHAIN, engine, tmp_path)


@pytest.mark.skipif(not shutil.which("gmx"), reason="GROMACS")
def test_a_small_mistake_in_the_stage_only_is_a_warning(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The tail correction hides most of a short cutoff: 42 of 4800 kJ/mol are left."""
    plant(monkeypatch, "stage-1-run.mdp", "rvdw = 0.9", "rvdw = 0.5")
    found = run(WATER, "GROMACS", tmp_path)
    assert found.end is not None and not found.end.ok
    assert any("Do not use these results" in text for text in found.warnings)


@pytest.mark.skipif(not shutil.which("lmp"), reason="LAMMPS")
def test_a_large_mistake_in_the_stage_only_stops_the_study(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    plant(monkeypatch, "in.lammps", "3.15061", "3.4")
    with pytest.raises(ValueError, match="another model than the study"):
        run(WATER, "LAMMPS", tmp_path)


@pytest.mark.parametrize("engine", ["OpenMM", "LAMMPS", "GROMACS"])
def test_masses_are_read_back_from_every_format(engine: str, tmp_path: Path) -> None:
    setup = Study.parse(WATER).setup()
    _md.write(translate(setup, engine), tmp_path)
    check_masses(setup, engine, tmp_path)
    other = Study.parse(WATER.replace("216", "215")).setup()
    with pytest.raises(ValueError, match="other masses"):
        check_masses(other, engine, tmp_path)


def test_a_shaken_structure_is_close_to_the_start_and_repeats() -> None:
    setup = Study.parse(WATER).setup()
    far = ((shaken(setup).positions - setup.positions) ** 2).sum(1) ** 0.5
    assert 0.3 * SHAKE < far.min() and far.max() <= SHAKE * (1 + 1e-9)
    assert (shaken(setup).positions == shaken(setup).positions).all()
