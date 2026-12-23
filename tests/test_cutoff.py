"""Portable two-site cutoff policy, including the discontinuous left force."""

import shutil
from pathlib import Path

import pytest

from kidepolku import (
    LAMMPS,
    NVE,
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

lj = LennardJones.for_substance("argon")


def test_limits() -> None:
    audit = lj.audit_cutoff(tail=False)
    assert audit.energy_offset.value == pytest.approx(0.016316891136 * 0.996, abs=1e-14)
    assert audit.inside_force.to(kJ_per_mol / nm).value == pytest.approx(
        -0.0389994774528 * 0.996 / 0.3405, abs=1e-12
    )
    assert audit.at_cutoff_energy.value == audit.at_cutoff_force.value == 0
    assert audit.provenance["tail"] is False
    assert (
        audit.provenance["settings_sha256"]
        != lj.with_parameters(cutoff=1 * nm)
        .audit_cutoff(tail=False)
        .provenance["settings_sha256"]
    )
    raw = lj.with_parameters(shift=False)
    for h in (1e-5, 5e-6):
        x = lj.cutoff - h * nm
        assert (lj.pair_energy(x) - raw.pair_energy(x)).value == pytest.approx(
            audit.energy_offset.value, abs=1e-14
        )
        assert lj.pair_force(x) == raw.pair_force(x)
        assert lj.pair_energy(x).value / h == pytest.approx(
            audit.inside_force.value, abs=6e-6
        )


def test_rejections() -> None:
    with pytest.raises(ValueError, match="Switch"):
        lj.audit_cutoff(tail=False, switch_start=0.8 * nm)
    with pytest.raises(ValueError, match="tail"):
        lj.audit_cutoff(tail=True)
    with pytest.raises(ValueError, match="shift"):
        lj.with_parameters(shift=False).audit_cutoff(tail=False)


@pytest.mark.skipif(not shutil.which("lmp"), reason="requires LAMMPS")
@pytest.mark.parametrize("offset", [-1e-5, 0.0, 1e-5])
def test_native_boundary(tmp_path: Path, offset: float) -> None:
    distance = lj.cutoff + offset * nm
    atoms = [
        Atom("Ar", (x, 1 * nm, 1 * nm), 0 * e, 39.948 * g_per_mol)
        for x in (0 * nm, distance)
    ]
    sim = Simulation(
        System.from_atoms(atoms, Box.cubic(3 * nm)),
        NVE(initial_temperature=85 * K),
        2 * fs,
        42,
        lj,
    )
    with pytest.warns(RuntimeWarning, match="Too few"):
        run = sim.run(1, LAMMPS(directory=tmp_path, forces=True))
    assert "pair_modify shift yes tail no" in (tmp_path / "in.lammps").read_text()
    assert run.thermo[0].potential_energy.value == pytest.approx(
        lj.pair_energy(distance).value, abs=1e-10
    )
    forces = run.trajectory[0].forces
    assert forces and forces[1][0].to(kJ_per_mol / nm).value == pytest.approx(
        lj.pair_force(distance).value, abs=1e-10
    )
