from dataclasses import replace
from pathlib import Path

import pytest

from kidepolku import (
    NPT,
    NVE,
    NVT,
    Atom,
    Box,
    K,
    LennardJones,
    Molecule,
    Simulation,
    System,
    Thermostat,
    bar,
    e,
    g_per_mol,
    kJ_per_mol,
    nm,
    ps,
)
from kidepolku.lammps.inputs import render_inputs

FIXTURES = Path(__file__).parent / "fixtures" / "lammps"


@pytest.fixture
def pair() -> Simulation:
    atoms = [
        Atom("Ar", (x * nm, 1.5 * nm, 1.5 * nm), 0 * e, 39.948 * g_per_mol)
        for x in (1, 1.4)
    ]
    return Simulation(
        System.from_atoms(atoms, Box.cubic(3 * nm)),
        NVT(85 * K),
        0.002 * ps,
        42,
        LennardJones(0.996 * kJ_per_mol, 0.3405 * nm, 0.85125 * nm, shift=True),
    )


def test_golden(pair: Simulation) -> None:
    rendered = render_inputs(
        pair, 2, thermo_every=1, dump_every=1, velocities=True, forces=True
    )
    assert rendered.data == (FIXTURES / "system.data").read_text()
    assert rendered.script == (FIXTURES / "in.lammps").read_text()
    assert rendered == render_inputs(
        pair, 2, thermo_every=1, dump_every=1, velocities=True, forces=True
    )


def test_integrators(pair: Simulation) -> None:
    script = render_inputs(
        replace(pair, ensemble=NVE(initial_temperature=60 * K)), 30
    ).script
    assert "velocity all create 60 42" in script and "all nve\n" in script
    assert "nvt" not in script and "vx" not in script and "fx" not in script
    bath = NVT(80 * K, Thermostat(1 * ps))
    assert "nvt temp 80 80 1000" in render_inputs(replace(pair, ensemble=bath), 100).script


def test_rejections(pair: Simulation) -> None:
    with pytest.raises(ValueError, match="NPT"):
        render_inputs(replace(pair, ensemble=NPT(85 * K, 1 * bar)), 10)
    with pytest.raises(ValueError, match="initial_temperature"):
        render_inputs(replace(pair, ensemble=NVE()), 10)
    with pytest.raises(ValueError, match="LennardJones"):
        render_inputs(replace(pair, potential=None), 10)
    for seed in (None, 0, 900000001):
        with pytest.raises(ValueError, match="seed"):
            render_inputs(replace(pair, seed=seed), 10)
    small = replace(pair.system, box=Box.cubic(1.7 * nm))
    with pytest.raises(ValueError, match="cutoff"):
        render_inputs(replace(pair, system=small), 1)
    with pytest.raises(ValueError, match="monatomic"):
        render_inputs(replace(pair, system=System([Molecule.water()], pair.system.box)), 10)
    a, b = pair.system.atoms()
    for atom in (
        replace(a, mass=None),
        replace(a, symbol="Ne"),
        replace(a, mass=1 * g_per_mol),
        replace(a, charge=1 * e),
    ):
        with pytest.raises(ValueError, match="species|neutral"):
            render_inputs(
                replace(pair, system=System.from_atoms([atom, b], pair.system.box)), 10
            )
    with pytest.raises(ValueError, match="positive"):
        render_inputs(pair, 0)
    with pytest.raises(ValueError, match="thermo_every"):
        render_inputs(pair, 2, thermo_every=0)
