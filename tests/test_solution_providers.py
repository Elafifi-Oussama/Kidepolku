"""Charge ledger, GROMACS translation and optional real aqueous dynamics."""

import csv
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
    Atom,
    Bond,
    K,
    Ligand,
    Molecule,
    OpenMM,
    Solution,
    angstrom,
    fs,
    g_per_cm3,
    kJ_per_mol,
    mol_per_liter,
    ps,
)
from kidepolku._ambertools import _charges, _check_orders, require
from kidepolku._solution_gromacs import _controls
from kidepolku.bio._graph import chemistry
from kidepolku.bio._pubchem import _graph

# A synthetic parser control, unrelated to a physical charge model.
_SQM = """AMBER SQM VERSION 19
QMMM: AM1
geometry converged !
Atom Element Mulliken Charge
  1 C 0.050
  2 O -0.051
Total Mulliken Charge = 0.000
Calculation Completed
"""
_MOL2 = """@<TRIPOS>MOLECULE
MOL
2 1 1 0 0
SMALL
bcc
@<TRIPOS>ATOM
1 C1 0 0 0 c 1 MOL 0.220000
2 O1 1.21 0 0 o 1 MOL -0.221000
@<TRIPOS>BOND
1 1 2 2
@<TRIPOS>SUBSTRUCTURE
"""
_MODEL = Molecule(
    [Atom("C"), Atom("O", (1.21 * angstrom, 0 * angstrom, 0 * angstrom))], [Bond(0, 1)]
)


def test_printed_charge_conservation() -> None:
    charges, data = _charges(_SQM, _MOL2, _MODEL)
    assert charges == pytest.approx([0.2205, -0.2205])
    assert data["raw_sum_e"] == pytest.approx(-0.001)
    assert data["uniform_offset_e"] == pytest.approx(0.0005)
    assert abs(data["corrected_sum_e"]) < 1e-14


@pytest.mark.parametrize(
    "old,new",
    [
        ("1 C1", "1 O1"),
        (" c 1 MOL", " n 1 MOL"),
        ("1.21", "12.1"),
        ("1 C1", "2 C1"),
        ("bcc", "USER_CHARGES"),
        ("0.220000", "nan"),
        ("0.220000", "0.2201"),
        ("1 1 2 2", "1 1 1 2"),
        ("1 1 2 2", "1 1 2 unknown"),
        ("1 1 2 2", ""),
    ],
)
def test_bad_bcc_output(old: str, new: str) -> None:
    with pytest.raises(ValueError):
        _charges(_SQM, _MOL2.replace(old, new), _MODEL)


@pytest.mark.parametrize(
    "old,new",
    [
        ("AM1", "PM3"),
        ("geometry converged", "geometry failed"),
        ("Calculation Completed", ""),
        ("0.000", "1.000"),
        ("2 O", "1 O"),
        ("1 C", "1 F"),
        ("0.050", "nan"),
        ("0.050", "0.250"),
    ],
)
def test_bad_sqm_output(old: str, new: str) -> None:
    with pytest.raises(ValueError):
        _charges(_SQM.replace(old, new), _MOL2, _MODEL)


def test_bond_order_change() -> None:
    pytest.importorskip("rdkit")
    graph = chemistry().MolFromSmiles("C=O")
    _check_orders(graph, _MOL2)
    with pytest.raises(ValueError, match="bond orders"):
        _check_orders(graph, _MOL2.replace("1 1 2 2", "1 1 2 1"))


def test_missing_sqm() -> None:
    with patch("kidepolku._ambertools.shutil.which", side_effect=["antechamber", None]):
        with pytest.raises(FileNotFoundError, match="sqm"):
            require()


def test_mesh_translation() -> None:
    controls = _controls(300, 0.001, 100, 10, 43, [3.242692295413812, 35, 35, 35])
    assert controls["continuation"] == "no"
    assert controls["fourier-nx"] == "35"
    assert controls["nstxout"] == "10" and controls["nstfout"] == "100"
    assert controls["integrator"] == "md-vv" and controls["gen-vel"] == "no"
    assert controls["tcoupl"] == "V-rescale"
    assert float(controls["ewald-rtol"]) == pytest.approx(3.670897357017688e-5, rel=1e-12)


@pytest.fixture
def solute(tmp_path: Path) -> Solution:
    pytest.importorskip("rdkit")
    entry = dict(CID=887, SMILES="CO", Charge=0, MolecularFormula="CH4O")
    raw = json.dumps(dict(PropertyTable={"Properties": [entry]})).encode()
    with patch("kidepolku.bio._cache._download", return_value=(raw, None)):
        compound = Ligand.from_pubchem("methanol", cache_dir=tmp_path)
    return compound.dissolve(
        confirm_cid=887,
        solvent="water",
        concentration=0.1 * mol_per_liter,
        density=1 * g_per_cm3,
        charges="AM1-BCC",
        seed=42,
    )


def test_no_fallback(solute: Solution, tmp_path: Path) -> None:
    pytest.importorskip("openmm")
    out = tmp_path / "absent"
    with patch("kidepolku._ambertools.shutil.which", return_value=None):
        with pytest.raises(FileNotFoundError, match="AM1-BCC"):
            solute.simulate(temperature=300 * K, duration=10 * fs, backend=OpenMM(out))
    assert not out.exists()
    with pytest.raises(FileNotFoundError, match="GROMACS"):
        replace(solute, charges="Gasteiger").run(
            temperature=300 * K,
            duration=10 * fs,
            backend=GROMACS(executable="missing-gmx-test", directory=out),
        )
    assert not out.exists()


_HAS_AMBER = bool(shutil.which("antechamber") and shutil.which("sqm"))


@pytest.mark.skipif(not _HAS_AMBER, reason="Optional AmberTools")
def test_independent_openff_wrapper(solute: Solution, tmp_path: Path) -> None:
    from kidepolku._ambertools import assign

    toolkit = pytest.importorskip("openff.toolkit")
    wrapper = pytest.importorskip("openff.toolkit.utils.ambertools_wrapper")
    graph = chemistry().AddHs(_graph(solute.origin))
    out = tmp_path / "bcc"
    charges = assign(graph, solute.molecule, out)
    mol = toolkit.Molecule.from_file(out / "solute.sdf")
    mol.assign_partial_charges(
        "am1bcc",
        toolkit_registry=wrapper.AmberToolsToolkitWrapper(),
        use_conformers=mol.conformers,
    )
    assert charges == pytest.approx(mol.partial_charges.m.tolist(), abs=1e-10, rel=0)
    assert charges[1] == pytest.approx(-0.5988, abs=0.003)
    assert abs(math.fsum(charges)) < 1e-12


@pytest.mark.parametrize("backend", ["OpenMM", "GROMACS"])
@pytest.mark.skipif(not _HAS_AMBER, reason="Optional AmberTools")
def test_am1bcc_solution(solute: Solution, tmp_path: Path, backend: str) -> None:
    for module in ("openmm", "openff.toolkit", "openff.interchange"):
        pytest.importorskip(module)
    out = tmp_path / "solution"
    if backend == "GROMACS":
        if not shutil.which("gmx"):
            pytest.skip("Optional GROMACS")
        pytest.importorskip("MDAnalysis")
    result = solute.simulate(
        temperature=300 * K,
        duration=20 * fs,
        backend=OpenMM(out) if backend == "OpenMM" else GROMACS(directory=out),
    )
    info = json.loads((out / "provenance.json").read_bytes())
    ledger = (out / "ambertools" / "provenance.json").read_bytes()
    assert info["ambertools_provenance_sha256"] == hashlib.sha256(ledger).hexdigest()
    charges = json.loads(ledger)
    assert charges["method"] == "AM1-BCC"
    assert abs(charges["corrected_sum_e"]) < 1e-10
    for name, digest in charges["sha256"].items():
        assert (
            hashlib.sha256((out / "ambertools" / name).read_bytes()).hexdigest() == digest
        )
    with (out / "solute.csv").open() as stream:
        applied = [float(row["charge_e"]) for row in csv.DictReader(stream)]
    assert applied == pytest.approx(
        [q + charges["uniform_offset_e"] for q in charges["raw_e"]]
    )
    assert info["engine"] == result.engine == backend
    assert (result.water_count, result.atom_count) == (553, 1665)
    assert result.times == (0 * ps, 0.01 * ps, 0.02 * ps)
    assert result.temperature[0].to(K).value > 0
    assert result.trajectory.is_file()
    assert result.potential_energy[0].to(kJ_per_mol).value == pytest.approx(
        info["relaxed_kJ_per_mol"], abs=1, rel=0
    )
    if backend == "GROMACS":
        assert info["thermostat"] == "V-rescale"
        assert result.trajectory.name == "run.trr"
        with pytest.raises(ValueError, match="image counters"):
            result.read_trajectory()
        assert [x["step"] for x in info["endpoint_checks"]] == [0, 20]
        for x in info["endpoint_checks"]:
            assert x["absolute_difference_kJ_mol"] < 1
            assert x["force_rms_kJ_mol_nm"] < 0.05
        assert "1 2 yes 0.5 0.8333333333" in (out / "system.top").read_text()
        assert (out / "run.tpr").is_file()
        # A reordered starting state must fail even with a valid native TRR.
        from kidepolku._solution_gromacs import _verify_trr
        from kidepolku.gromacs import _read_xvg

        mm = pytest.importorskip("openmm")
        state = mm.XmlSerializer.deserialize((out / "initial.xml").read_text())
        xyz = state.getPositions(asNumpy=True).value_in_unit(mm.unit.nanometer)
        vel = state.getVelocities(asNumpy=True).value_in_unit(
            mm.unit.nanometer / mm.unit.picosecond
        )
        assert info["endpoint_checks"][0]["initial_velocity_max_nm_ps"] < 1e-4
        series = _read_xvg(out / "energy.xvg", 2, 0.01, 1665, constraints=3 * 553)
        with pytest.raises(ValueError, match="initial velocities"):
            _verify_trr(
                result.trajectory,
                None,
                xyz,
                vel + 0.01,
                series,
                0.001,
                10,
                result.side.value,
            )
        xyz[[0, 1]] = xyz[[1, 0]]
        with pytest.raises(ValueError, match="site order"):
            _verify_trr(
                result.trajectory, None, xyz, vel, series, 0.001, 10, result.side.value
            )
    else:
        assert result.trajectory.name == "trajectory.dcd"
        assert info["integrator"] == "LangevinMiddle"
