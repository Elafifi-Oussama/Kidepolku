"""One-solute volume, native model and trajectory checks, with no network calls."""

import csv
import hashlib
import json
import math
import shutil
from dataclasses import replace
from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest

from kidepolku import (
    LAMMPS,
    XTB,
    K,
    Ligand,
    OpenMM,
    Solution,
    SolutionRun,
    fs,
    g_per_cm3,
    kJ_per_mol,
    m,
    mol,
    mol_per_liter,
    nm,
    ps,
)
from kidepolku._solution_openmm import _check_system

CAFFEINE = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"


def compound(
    path: Path, smiles: str = CAFFEINE, formula: str = "C8H10N4O2", charge: int = 0
) -> Ligand:
    fields = dict(CID=2519, MolecularFormula=formula, Charge=charge, SMILES=smiles)
    data = json.dumps(dict(PropertyTable=dict(Properties=[fields]))).encode()
    with patch("kidepolku.bio._cache._download", return_value=(data, None)):
        return Ligand.from_pubchem("caffeine", cache_dir=path)


def plan(ligand: Ligand) -> Solution:
    return ligand.dissolve(
        confirm_cid=2519,
        solvent="water",
        concentration=0.1 * mol_per_liter,
        density=1 * g_per_cm3,
        charges="Gasteiger",
        seed=42,
    )


def test_litre_scale() -> None:
    assert 1 * mol_per_liter == 1000 * mol / m**3


@pytest.fixture
def solution(tmp_path: Path) -> Solution:
    pytest.importorskip("rdkit")
    return plan(compound(tmp_path))


def test_fixed_volume(solution: Solution) -> None:
    assert solution.side.to(nm).value == pytest.approx(2.5512305055324735, abs=1e-12)
    volume_L = (solution.side.to(m).value ** 3) * 1000
    assert 1 / (6.02214076e23 * volume_L) == pytest.approx(0.1, abs=1e-14)
    assert len(solution.molecule.atoms) == 24
    assert solution.parameters["charge_override"] == "Gasteiger"
    assert solution.origin.record_sha256 == solution.compound.assets[0].sha256
    assert replace(solution, concentration=100 * mol / m**3).side == solution.side


@pytest.mark.parametrize(
    "changes",
    [
        {"solvent": "ethanol"},
        {"seed": True},
        {"seed": 2147483646},
        {"charges": "auto"},
        {"confirm_cid": 180},
        {"concentration": 0 * mol_per_liter},
        {"concentration": 1 * mol_per_liter},
        {"concentration": 0.1},
        {"concentration": 0.1 * nm},
        {"density": 1 * mol_per_liter},
        {"density": -1 * g_per_cm3},
        {"geometry": "structure.xyz"},
    ],
)
def test_bad_request(solution: Solution, changes: dict[str, Any]) -> None:
    with pytest.raises(ValueError):
        replace(solution, **changes)


@pytest.mark.parametrize(
    "smiles,formula,charge",
    [
        ("C[NH3+]", "CH6N+", 1),
        ("C[N+](=O)[O-]", "CH3NO2", 0),
        ("O", "H2O", 0),
        ("CO.C", "C2H8O", 0),
        ("CC(O)CC", "C4H10O", 0),
    ],
)
def test_bad_solute(tmp_path: Path, smiles: str, formula: str, charge: int) -> None:
    pytest.importorskip("rdkit")
    with pytest.raises(ValueError):
        plan(compound(tmp_path, smiles, formula, charge))


@pytest.mark.parametrize(
    "changes",
    [
        {"backend": LAMMPS()},
        {"temperature": 300},
        {"temperature": 400 * K},
        {"duration": 1.5 * fs},
        {"sample_every": 3 * fs},
        {"timestep": 2 * fs},
        {"timestep": 0 * fs},
        {"duration": 1 * nm},
        {"sample_every": 0.1 * fs},
    ],
)
def test_reject_before_execution(solution: Solution, changes: dict[str, Any]) -> None:
    args: dict[str, Any] = dict(temperature=300 * K, duration=100 * fs, backend=OpenMM())
    with patch("kidepolku._solution_openmm.run") as engine:
        with pytest.raises(ValueError):
            solution.simulate(**(args | changes))
        engine.assert_not_called()


@pytest.mark.skipif(not shutil.which("xtb"), reason="Optional xTB executable")
def test_optimized_geometry_handoff(tmp_path: Path, solution: Solution) -> None:
    study = solution.compound.quantum(
        confirm_cid=2519, charge=0, multiplicity=1, method="GFN2-xTB", seed=42
    )
    relaxed = study.optimize(backend=XTB(directory=tmp_path / "xtb"))
    request = replace(solution, geometry=relaxed)
    assert request.molecule == relaxed.molecule != solution.molecule
    assert request.parameters["xtb_final_study_sha256"] == relaxed.final_study.fingerprint
    with pytest.raises(ValueError, match="different PubChem"):
        replace(request, compound=compound(tmp_path / "different", "CO", "CH4O"))
    (relaxed.directory / "optimized.xyz").write_text("changed")
    with pytest.raises(ValueError, match="Changed xTB"):
        request.run(
            temperature=300 * K, duration=100 * fs, backend=OpenMM(tmp_path / "never")
        )
    assert not (tmp_path / "never").exists()


@pytest.fixture(scope="module")
def result(tmp_path_factory: pytest.TempPathFactory) -> SolutionRun:
    for module in ("rdkit", "openmm", "openff.toolkit", "openff.interchange"):
        pytest.importorskip(module)
    path = tmp_path_factory.mktemp("aqueous")
    return plan(compound(path)).simulate(
        temperature=300 * K, duration=20 * fs, backend=OpenMM(path / "run")
    )


def test_native_cell_and_samples(result: SolutionRun) -> None:
    out = result.directory
    data = json.loads((out / "provenance.json").read_bytes())
    for name, digest in data["sha256"].items():
        assert hashlib.sha256((out / name).read_bytes()).hexdigest() == digest
    assert data["parameters"]["pubchem"]["cid"] == 2519
    assert data["parameters"]["water_model"] == "rigid TIP3P"
    assert (data["integrator_seed"], data["velocity_seed"]) == (43, 44)
    assert data["relaxed_kJ_per_mol"] < data["packed_kJ_per_mol"]
    assert result.times == (0 * ps, 0.01 * ps, 0.02 * ps)
    assert result.water_count == round((10000 - 194.19145) / 18.015324) == 544
    assert result.atom_count == 24 + 3 * 544
    assert result.density.to(g_per_cm3).value == pytest.approx(0.9994527706, abs=1e-10)
    assert result.concentration.to(mol_per_liter).value == pytest.approx(0.1)
    assert result.minimization.constraints == 3 * 544
    assert result.minimization.passes[-1] < result.minimization.cap
    assert result.potential_energy[0].to(kJ_per_mol).value == pytest.approx(
        data["relaxed_kJ_per_mol"]
    )
    dof = 3 * 24 + 6 * 544 - 3
    assert data["degrees_of_freedom"] == dof
    for ke, t in zip(result.kinetic_energy, result.temperature, strict=True):
        assert t.to(K).value == pytest.approx(
            2 * ke.to(kJ_per_mol).value / (0.00831446261815324 * dof)
        )
    with pytest.raises(ValueError, match="Too short"):
        result.diagnose("temperature")
    with pytest.raises(ValueError, match="Choose"):
        result.diagnose("pressure")


def test_native_parameters_and_replay(result: SolutionRun) -> None:
    mm = pytest.importorskip("openmm")
    out = result.directory
    u = mm.unit
    system = mm.XmlSerializer.deserialize((out / "system.xml").read_text())
    state = mm.XmlSerializer.deserialize((out / "initial.xml").read_text())
    velocities = state.getVelocities().value_in_unit(u.nanometer / u.picosecond)
    for axis in range(3):
        momentum = math.fsum(
            system.getParticleMass(i).value_in_unit(u.dalton) * v[axis]
            for i, v in enumerate(velocities)
        )
        assert abs(momentum) < 1e-8
    with (out / "solute.csv").open() as stream:
        charges = [float(row["charge_e"]) for row in csv.DictReader(stream)]
    assert len(charges) == 24
    assert abs(math.fsum(charges)) < 1e-10
    assert charges[7] == pytest.approx(-0.2666748, abs=1e-7)
    (nb,) = [force for force in system.getForces() if isinstance(force, mm.NonbondedForce)]
    assert nb.getNonbondedMethod() == mm.NonbondedForce.PME
    assert nb.getNumExceptions() == 3 * 544 + 114
    q = [
        nb.getParticleParameters(i)[0].value_in_unit(u.elementary_charge)
        for i in range(result.atom_count)
    ]
    assert q[:24] == pytest.approx(charges, abs=1e-12)
    assert q[24:] == [-0.834, 0.417, 0.417] * 544
    assert abs(math.fsum(q)) < 1e-9
    # Re-evaluate the serialized positions with a different OpenMM platform.
    ctx = mm.Context(
        system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference")
    )
    ctx.setPositions(state.getPositions())
    pe = (
        ctx.getState(getEnergy=True)
        .getPotentialEnergy()
        .value_in_unit(u.kilojoule_per_mole)
    )
    assert pe == pytest.approx(result.potential_energy[0].value, abs=0.05, rel=0)
    with pytest.raises(ValueError, match="charge order"):
        _check_system(mm, system, charges[::-1], 544, result.side.value)
    system.setConstraintParameters(0, 24, 25, 0.1)
    with pytest.raises(ValueError, match="constraint"):
        _check_system(mm, system, charges, 544, result.side.value)


def test_read_back_water_and_ligand(result: SolutionRun, tmp_path: Path) -> None:
    mm = pytest.importorskip("openmm")
    pytest.importorskip("MDAnalysis")
    trace = result.read_trajectory()
    assert trace.select(residue_name="LIG").indices == tuple(range(24))
    assert len(trace.select(residue_name="HOH", element="O").indices) == 544
    assert [f.step for f in trace.frames] == [0, 10, 20]
    assert tuple(f.time for f in trace.frames) == result.times
    coords = trace.unwrap().frames[-1].positions
    state = mm.XmlSerializer.deserialize((result.directory / "final.xml").read_text())
    xyz = state.getPositions().value_in_unit(mm.unit.nanometer)
    assert (
        max(
            abs(coord.value - v)
            for row, native in zip(coords, xyz, strict=True)
            for coord, v in zip(row, native, strict=True)
        )
        < 5e-7
    )
    for i in range(24, 1656, 3):
        assert math.dist(xyz[i], xyz[i + 1]) == pytest.approx(0.09572, abs=1e-6)
    copy = shutil.copytree(result.directory, tmp_path / "copy")
    (copy / "system.pdb").write_text((copy / "system.pdb").read_text() + "\n")
    with pytest.raises(ValueError, match="SHA-256"):
        replace(result, directory=copy).read_trajectory()


def test_cap_on_final_pass_stops_before_dynamics(
    solution: Solution, tmp_path: Path
) -> None:
    for module in ("openmm", "openff.toolkit", "openff.interchange"):
        pytest.importorskip(module)
    path = tmp_path / "rejected"
    with patch("kidepolku._solution_openmm.minimize") as minimize:
        minimize.return_value.cap = 500
        minimize.return_value.passes = (16, 500)
        with pytest.raises(ValueError, match="unresolved"):
            solution.run(temperature=300 * K, duration=10 * fs, backend=OpenMM(path))
    assert not (path / "trajectory.dcd").exists()
    assert not (path / "provenance.json").exists()
