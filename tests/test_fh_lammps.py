"""FH2 preflight, real-unit table, provenance and direct LAMMPS pair observations."""

import hashlib
import json
import math
import shutil
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import (
    GROMACS,
    LAMMPS,
    NVE,
    NVT,
    Atom,
    Box,
    FeynmanHibbsLennardJones,
    K,
    OpenMM,
    Simulation,
    System,
    angstrom,
    e,
    fs,
    g_per_mol,
    kJ_per_mol,
    nm,
)


def argon(t: int = 85) -> FeynmanHibbsLennardJones:
    return FeynmanHibbsLennardJones.for_substance("argon", temperature=t * K, order=2)


def pair(model: FeynmanHibbsLennardJones, distance: float = 0.4) -> Simulation:
    atoms = [
        Atom("Ar", (x * nm, 1 * nm, 1 * nm), 0 * e, 39.948 * g_per_mol)
        for x in (0, distance)
    ]
    return Simulation(
        System.from_atoms(atoms, Box.cubic(3 * nm)),
        NVT(model.temperature),
        1 * fs,
        42,
        model,
    )


@pytest.mark.parametrize("engine", [OpenMM(), GROMACS()])
def test_unsupported_before_any_engine_call(
    engine: OpenMM | GROMACS, tmp_path: Path
) -> None:
    sim = pair(argon())
    backend = replace(engine, directory=tmp_path)
    assert not sim.check(backend).ok and "FH2" in str(sim.check(backend))
    with (
        patch("kidepolku.gromacs.subprocess.run") as process,
        patch("kidepolku._openmm_lj.import_module") as loader,
    ):
        with pytest.raises(ValueError, match="FH2"):
            sim.run(10, backend)
        process.assert_not_called()
        loader.assert_not_called()
    assert not list(tmp_path.iterdir())


def test_preflight_consistency(tmp_path: Path) -> None:
    model = argon()
    sim = pair(model)
    backend = LAMMPS(directory=tmp_path)
    assert sim.check(backend).status == "ok"
    for bad in (
        replace(sim, ensemble=NVT(80 * K)),
        replace(sim, ensemble=NVE(initial_temperature=85 * K)),
        pair(model.with_parameters(reduced_mass=20 * g_per_mol)),
        pair(model, 0.2),
        pair(model.with_parameters(cutoff=1.4 * nm)),
    ):
        assert not bad.check(backend).ok
        with pytest.raises(ValueError, match="FH2"):
            backend.prepare(bad, 5)
    assert not list(tmp_path.iterdir())


def test_visible_table_and_provenance(tmp_path: Path) -> None:
    model = argon().with_parameters(cutoff=9 * angstrom, temperature=100 * K)
    sim = pair(model)
    plan = LAMMPS(directory=tmp_path / "a").prepare(sim, 20)
    other = LAMMPS(directory=tmp_path / "b").prepare(sim, 20)
    assert plan.hashes == other.hashes
    script = (plan.directory / "in.lammps").read_text()
    assert "velocity all create 100 42" in script
    assert (
        "pair_style table linear 32769" in script
        and "pair_coeff 1 1 fh2.table FH2" in script
    )
    assert "lj/cut" not in script
    table = (plan.directory / "fh2.table").read_bytes()
    record = json.loads((plan.directory / "provenance.json").read_text())
    assert record["files_sha256"]["fh2.table"] == hashlib.sha256(table).hexdigest()
    assert record["backend"]["pair_table"]["grid"] == "RSQ"
    lj = record["inputs"]["potential"]
    assert lj["name"] == "FeynmanHibbsLennardJones" and lj["order"] == 2
    assert lj["source"] == model.source and lj["reduced_mass_g_per_mol"] == 19.974
    assert lj["preset"]["defaults"]["temperature_K"] == 85
    assert lj["preset"]["overrides"] == {"cutoff_nm": 0.9, "temperature_K": 100}
    lines = table.decode().splitlines()
    assert lines[0] == "# UNITS: real" and lines[4] == "FH2"
    assert lines[5].split()[:3] == ["N", "32769", "RSQ"]
    low, high = map(float, lines[5].split()[3:])
    assert low == pytest.approx(0.65 * 3.405) and high == 9
    rows = lines[7:]
    assert len(rows) == 32769
    for i in (0, 100, 10971, 24000, 32767, 32768):
        index, r, energy, force = map(float, rows[i].split())
        assert index == i + 1
        assert r == pytest.approx(
            math.sqrt(low**2 + (high**2 - low**2) * i / 32768), rel=1e-14
        )
        # Compare the final interpolation node to the analytic limit from below.
        q = (r / 10) * nm if i < 32768 else model.cutoff - 1e-12 * nm
        assert energy * 4.184 == pytest.approx(
            model.pair_energy(q).value, rel=1e-10, abs=1e-11
        )
        assert force * 41.84 == pytest.approx(
            model.pair_force(q).value, rel=1e-10, abs=1e-10
        )


@pytest.mark.skipif(shutil.which("lmp") is None, reason="Optional local LAMMPS")
@pytest.mark.parametrize(
    ("t", "r", "shift"),
    [
        (40, 0.35, False),
        (85, 0.3405, True),
        (85, 0.3827841762444096, True),
        (85, 0.42, True),
        (200, 0.5, True),
        (85, 0.851249, True),
        (85, 0.85125, True),
        (85, 0.9, True),
    ],
)
def test_real_fh2_pair(tmp_path: Path, t: int, r: float, shift: bool) -> None:
    model = argon(t).with_parameters(shift=shift)
    with pytest.warns(RuntimeWarning, match="Too few"):
        run = pair(model, r).run(1, LAMMPS(directory=tmp_path, forces=True))
    assert run.thermo[0].temperature.value == pytest.approx(t)
    observed = run.thermo[0].potential_energy.to(kJ_per_mol).value
    forces = run.trajectory[0].forces
    assert forces is not None
    force = forces[1][0].to(kJ_per_mol / nm).value
    assert forces[0][0].value == pytest.approx(-force, abs=1e-10)
    expected = model.pair_energy(r * nm).value
    expected_force = model.pair_force(r * nm).value
    print(t, r, expected, observed, expected_force, force)
    assert observed == pytest.approx(expected, abs=1e-6)
    assert force == pytest.approx(expected_force, abs=3e-5)
    assert (
        run.hashes["fh2.table"]
        == hashlib.sha256((tmp_path / "fh2.table").read_bytes()).hexdigest()
    )
