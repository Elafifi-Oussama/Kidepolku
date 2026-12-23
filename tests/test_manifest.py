"""Native three-engine control with offline, record-specific tampering checks."""

import shutil
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import (
    GROMACS,
    LAMMPS,
    NVE,
    ArgonManifest,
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
    nm,
)


def test_triplet(tmp_path: Path) -> None:
    pytest.importorskip("openmm")
    if not shutil.which("gmx") or not shutil.which("lmp"):
        pytest.skip("Three native engines required")
    atom = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
    sim = Simulation(
        System.from_atoms([atom] * 216, Box.cubic(2.2 * nm)).on_grid((6, 6, 6)),
        NVE(initial_temperature=85 * K, shared_velocities=True),
        1 * fs,
        42,
        LennardJones.for_substance("argon"),
    )
    folders = {name: tmp_path / name for name in ("LAMMPS", "OpenMM", "GROMACS")}
    sim.run(
        100,
        LAMMPS(directory=folders["LAMMPS"], thermo_every=1, dump_every=1, block_size=10),
    )
    sim.run(100, OpenMM(directory=folders["OpenMM"]))
    sim.run(100, GROMACS(directory=folders["GROMACS"]))
    path = tmp_path / "inventory.json"
    with pytest.raises(ValueError, match="protocol"):
        ArgonManifest.create(replace(sim, seed=43), path, directories=folders)
    assert not path.exists()
    saved = ArgonManifest.create(sim, path, directories=folders)
    assert str(tmp_path) not in path.read_text()
    with (
        patch("subprocess.run", side_effect=AssertionError),
        patch("socket.socket.connect", side_effect=AssertionError),
    ):
        pin = ArgonManifest(path, saved.sha256)
        assert all(pin.recheck(folders).values())
        for name, filename in [
            ("LAMMPS", "trajectory.dump"),
            ("OpenMM", "trajectory.dcd"),
            ("GROMACS", "run.trr"),
            ("OpenMM", "provenance.json"),
        ]:
            target = folders[name] / filename
            original = target.read_bytes()
            target.write_bytes(original[:-1] + bytes([original[-1] ^ 1]))
            assert pin.recheck(folders) == {k: k != name for k in folders}
            target.write_bytes(original)
        assert all(pin.recheck(folders).values())
        path.write_bytes(path.read_bytes() + b" ")
        with pytest.raises(ValueError, match="manifest"):
            pin.recheck(folders)
