"""One step-zero GROMACS pair against analytical LJ and two engine controls."""

import json
import shutil
from pathlib import Path

import pytest

from kidepolku import (
    GROMACS,
    LAMMPS,
    NVE,
    Atom,
    Box,
    K,
    LennardJones,
    OpenMM,
    Simulation,
    System,
    e,
    fs,
    g_per_mol,
    kJ_per_mol,
    nm,
)
from kidepolku._portable import initial_state
from kidepolku.gromacs import _ordered_forces


def pair(x: float) -> Simulation:
    atoms = [
        Atom("Ar", (q * nm, 1 * nm, 1 * nm), 0 * e, 39.948 * g_per_mol)
        for q in (0.25, 0.25 + x)
    ]
    return Simulation(
        System.from_atoms(atoms, Box.cubic(2 * nm)),
        NVE(initial_temperature=85 * K, shared_velocities=True),
        1 * fs,
        42,
        LennardJones.for_substance("argon"),
    )


@pytest.mark.parametrize("x", [0.35, 0.4])
def test_three_engines(tmp_path: Path, x: float) -> None:
    if not shutil.which("gmx") or not shutil.which("lmp"):
        pytest.skip("Requires GROMACS and LAMMPS")
    mm = pytest.importorskip("openmm")
    pytest.importorskip("MDAnalysis")
    sim = pair(x)
    sample = GROMACS(directory=tmp_path / "gmx").energy_forces(sim)
    assert sample.atom_ids == (1, 2)
    with pytest.warns(RuntimeWarning, match="Too few"):
        lmp = sim.run(1, LAMMPS(directory=tmp_path / "lmp", forces=True))
        omm = sim.run(1, OpenMM(directory=tmp_path / "omm"))
    state = mm.XmlSerializer.deserialize((omm.directory / "initial.xml").read_text())
    forces = state.getForces().value_in_unit(mm.unit.kilojoule_per_mole / mm.unit.nanometer)
    other = lmp.trajectory[0].forces
    assert other
    q = (0.3405 / x) ** 6
    shift = 0.4**6
    u = 4 * 0.996 * (q * q - q - shift * shift + shift)
    f = 24 * 0.996 * (2 * q * q - q) / x
    print(x, u, sample.energy, f, sample.forces)
    assert sample.energy.value == pytest.approx(u, abs=5e-6)
    assert lmp.thermo[0].potential_energy.value == pytest.approx(u, abs=1e-9)
    assert state.getPotentialEnergy().value_in_unit(
        mm.unit.kilojoule_per_mole
    ) == pytest.approx(u, abs=1e-9)
    for i, target in enumerate((-f, f)):
        fx, fy, fz = sample.forces[i]
        assert fy.value == fz.value == 0
        assert fx.to(kJ_per_mol / nm).value == pytest.approx(target, abs=0.0002)
        assert other[i][0].to(kJ_per_mol / nm).value == pytest.approx(target, abs=1e-9)
        assert forces[i][0] == pytest.approx(target, abs=1e-9)
    assert (
        "run.trr"
        in json.loads((sample.directory / "provenance.json").read_text())["sha256"]
    )


def test_wrong_ids(tmp_path: Path) -> None:
    folder = GROMACS(directory=tmp_path).prepare(pair(0.4), 1)
    state = initial_state(pair(0.4), 1)
    gro = folder / "system.gro"
    coords = [list(position) for position in state.positions]
    with pytest.raises(ValueError, match="order"):
        _ordered_forces(gro, state, coords[::-1], coords)
    lines = gro.read_text().splitlines()
    lines[3] = lines[3][:15] + "    1" + lines[3][20:]
    gro.write_text("\n".join(lines))
    with pytest.raises(ValueError, match="identity"):
        _ordered_forces(gro, state, coords, coords)
