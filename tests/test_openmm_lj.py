"""Check synchronized LJ energy, minimum-image virial and native OpenMM files."""

import csv
import struct
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import (
    NVE,
    NVT,
    Atom,
    Box,
    K,
    LennardJones,
    Simulation,
    System,
    e,
    fs,
    g_per_mol,
    kJ_per_mol,
    nm,
)
from kidepolku._openmm_lj import execute


def _study(r: float, *, portable: bool = True) -> Simulation:
    # Only the first two atoms interact, across the periodic x boundary.
    atoms = [
        Atom("Ar", (x * nm, 1 * nm, 1 * nm), 0 * e, 39.948 * g_per_mol)
        for x in (0.1, 2.1 - r)
    ]
    atoms.append(Atom("Ar", (1 * nm, 0.1 * nm, 0.1 * nm), 0 * e, 39.948 * g_per_mol))
    return Simulation(
        System.from_atoms(atoms, Box.cubic(2 * nm)),
        NVE(initial_temperature=85 * K, shared_velocities=True)
        if portable
        else NVT(85 * K),
        2 * fs,
        42,
        LennardJones.for_substance("argon"),
    )


def test_reject_thermostat_before_openmm_import(tmp_path: Path) -> None:
    with patch("kidepolku._openmm_lj.import_module") as loader, pytest.raises(ValueError):
        execute(_study(0.4, portable=False), 10, tmp_path)
    loader.assert_not_called()
    assert not list(tmp_path.iterdir())


def test_optional_openmm_lj_installation(tmp_path: Path) -> None:
    with (
        patch("kidepolku._openmm_lj.import_module", side_effect=ImportError),
        pytest.raises(RuntimeError, match="openmm"),
    ):
        execute(_study(0.4), 10, tmp_path)
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("distance", [0.3405, 0.4, 0.92])
def test_openmm_lj_real_periodic_pair(distance: float, tmp_path: Path) -> None:
    mm = pytest.importorskip("openmm")
    study = _study(distance)
    with pytest.warns(RuntimeWarning, match="Too few data"):
        run = execute(study, 10, tmp_path)
    with (tmp_path / "thermo.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert [int(row["step"]) for row in rows] == list(range(11))
    initial = rows[0]
    potential = study.potential
    assert isinstance(potential, LennardJones)
    expected_force = potential.pair_force(distance * nm).to(kJ_per_mol / nm).value
    expected_pe = potential.pair_energy(distance * nm).to(kJ_per_mol).value
    expected_ke = 0.5 * (3 * 3 - 3) * 0.00831446261815324 * 85
    expected_pa = (
        (2 * expected_ke + distance * expected_force) * 1000 / (3 * 8e-27 * 6.02214076e23)
    )
    assert float(initial["K"]) == pytest.approx(85)
    assert float(initial["kinetic_kJ_mol"]) == pytest.approx(expected_ke)
    assert float(initial["potential_kJ_mol"]) == pytest.approx(expected_pe)
    assert float(initial["Pa"]) == pytest.approx(expected_pa)
    snapshot = mm.XmlSerializer.deserialize((tmp_path / "initial.xml").read_text())
    force = snapshot.getForces().value_in_unit(
        mm.unit.kilojoules_per_mole / mm.unit.nanometer
    )
    assert force[0][0] == pytest.approx(expected_force)
    assert force[1][0] == pytest.approx(-expected_force)
    assert force[2][0] == pytest.approx(0)
    with run.trajectory.open("rb") as stream:
        assert struct.unpack("<i4siii", stream.read(20)) == (84, b"CORD", 11, 0, 1)
    final = mm.XmlSerializer.deserialize((tmp_path / "final.xml").read_text())
    velocities = final.getVelocities().value_in_unit(mm.unit.nanometer / mm.unit.picosecond)
    ke = 0.5 * 39.948 * sum(x * x for v in velocities for x in v)
    assert float(rows[-1]["kinetic_kJ_mol"]) == pytest.approx(ke)
    for name in ("system", "integrator"):
        assert mm.XmlSerializer.deserialize((tmp_path / f"{name}.xml").read_text())
