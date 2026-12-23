"""Quantum translation, refusals, unit checks and optional real calculations."""

import csv
import hashlib
import json
import shutil
from dataclasses import replace
from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest

from kidepolku import (
    Atom,
    Molecule,
    NWChem,
    OpenMM,
    PySCF,
    QuantumStudy,
    Simulation,
    Substance,
    angstrom,
    kJ_per_mol,
    nm,
)
from kidepolku.nwchem import _parse
from kidepolku.quantum import BOHR_NM, HARTREE_KJ_MOL, ElectronicOutput


def water(method: str = "RHF", basis: str = "STO-3G") -> QuantumStudy:
    return Substance("water").quantum(method=method, basis=basis, charge=0, multiplicity=1)


def test_translations() -> None:
    plan = water()
    with (
        patch("subprocess.run") as launch,
        patch("kidepolku.pyscf_backend.import_module") as load,
    ):
        deck = plan.translate(backend=NWChem("absent"))
        args = json.loads(plan.translate(backend=PySCF()))
        launch.assert_not_called()
        load.assert_not_called()
    assert "geometry units au noautosym nocenter noautoz" in deck
    assert "charge 0\nbasis spherical\n * library sto-3g" in deck
    assert deck.endswith("task scf gradient\n")
    assert args["molecule"]["atom"][1][1][1] == pytest.approx(-1.430522677312, abs=1e-11)
    assert args["molecule"]["unit"] == "Bohr"
    assert args["molecule"]["spin"] == 0 and args["driver"] == "RHF"
    assert plan.electrons == 10
    other = water("pbe0", "6-31g")
    assert plan.fingerprint != other.fingerprint
    assert "xc pbe0" in other.translate(backend=NWChem())
    assert json.loads(other.translate(backend=PySCF()))["grid_response"] is True


@pytest.mark.parametrize(
    "name,size",
    [
        ("water", 3),
        ("hydrogen", 2),
        ("ammonia", 4),
        ("methane", 5),
        ("carbon dioxide", 3),
        ("ethanol", 9),
        ("(S)-butan-2-ol", 15),
    ],
)
def test_named_geometry(name: str, size: int) -> None:
    assert name in Substance.names()
    seed = None
    if name.endswith("ol"):
        pytest.importorskip("rdkit")
        seed = 42
    study = Substance(name).quantum(
        method="RHF", basis="STO-3G", charge=0, multiplicity=1, seed=seed
    )
    assert len(study.centers) == size
    if seed:
        assert study.molecule.source_sha256 and "ETKDGv3 seed 42" in study.source
    assert name in study.source


def test_xyz_conversion_and_identity(tmp_path: Path) -> None:
    p = tmp_path / "mine.xyz"
    p.write_text("3\nuser frame\nO 0 0 0\nH 0 -.757 .587\nH 0 .757 .587\n")
    study = Molecule.from_file(p, unit=angstrom).quantum(
        method="rhf", basis="sto-3g", charge=0, multiplicity=1
    )
    assert study.centers == water().centers
    assert study.parameters["source_sha256"] == hashlib.sha256(p.read_bytes()).hexdigest()
    assert study.translate(backend=NWChem()) == water().translate(backend=NWChem())
    p.write_text("2\nion\nO 0 0 0\nH 0 0 .097\n")
    ion = Molecule.from_file(p, unit=nm).quantum(
        method="RHF", basis="6-31G", charge=-1, multiplicity=1
    )
    assert ion.electrons == 10 and "charge -1" in ion.translate(backend=NWChem())


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(method="UHF"),
        dict(method="RHF\ntask dft optimize"),
        dict(basis="guess"),
        dict(basis="sto-3g\nend"),
        dict(multiplicity=3),
        dict(multiplicity=True),
        dict(charge=False),
        dict(charge=1),
        dict(charge=-20),
        dict(molecule=Molecule([Atom("Na")])),
        dict(molecule=Molecule([Atom("H"), Atom("H")])),
        dict(molecule=Molecule.water()),
    ],
)
def test_bad_request(kwargs: dict[str, Any]) -> None:
    with pytest.raises(ValueError):
        replace(water(), **kwargs)


def test_refuse_substitution(simulation: Simulation, tmp_path: Path) -> None:
    classical: Any = OpenMM(tmp_path)
    quantum: Any = PySCF(tmp_path)
    with pytest.raises(ValueError, match="PySCF"):
        water().run(backend=classical)
    with pytest.raises(ValueError, match="OpenMM"):
        Substance("ethanol").single_point(seed=1).run(backend=quantum)
    assert not simulation.check(backend=quantum).ok
    with pytest.raises(ValueError, match="dynamics"):
        simulation.run(1, backend=quantum)
    with pytest.raises(FileNotFoundError, match="NWChem"):
        water().run(backend=NWChem("missing-kidepolku-nwchem", tmp_path))
    with (
        patch("kidepolku.pyscf_backend.import_module", side_effect=ImportError),
        pytest.raises(RuntimeError, match="pyscf"),
    ):
        water().run(backend=PySCF(tmp_path))
    assert not list(tmp_path.iterdir())


def test_named_geometry_needs_explicit_choices() -> None:
    for name, seed, charge in [
        ("ethanol", None, 0),
        ("water", 42, 0),
        ("argon", None, 0),
        ("water", None, 2),
    ]:
        with pytest.raises(ValueError):
            Substance(name).quantum(
                method="RHF", basis="STO-3G", charge=charge, multiplicity=1, seed=seed
            )


# Shortened output from the local 7.2.3 water control, no environment metadata.
OUTPUT = """(NWChem) 7.2.3
 * sto-3g on all atoms
 closed shells = 5
 charge = 0.00
 Final RHF results
 Total SCF energy = -74.963063130185
 RHF ENERGY GRADIENTS

 atom coordinates gradient
 x y z x y z
 1 O 0.000000 0.000000 0.000000 -0.000000 0.000000 0.061009
 2 H 0.000000 -1.430523 1.109269 -0.000000 0.023592 -0.030504
 3 H 0.000000 1.430523 1.109269 -0.000000 -0.023592 -0.030504

 Total times  cpu:  0.1s wall:  0.1s
"""


@pytest.mark.parametrize(
    "old,new",
    [
        ("Final RHF", "not converged"),
        ("Total times", "aborted"),
        ("0.061009", "NaN"),
        ("2 H", "2 O"),
        ("2 H", "1 H"),
        ("-1.430523", "1.430523"),
        ("charge = 0", "charge = 1"),
        ("sto-3g", "6-31g"),
        ("shells = 5", "shells = 4"),
        ("Total SCF", "Total DFT"),
        ("RHF ENERGY", "DFT ENERGY"),
        ("3 H", "\n3 H"),
        ("-74.963063130185", "inf"),
        ("Total times", "Total SCF energy = -75\nTotal times"),
    ],
)
def test_reject_unsafe_results(old: str, new: str) -> None:
    assert old in OUTPUT
    with pytest.raises(ValueError):
        _parse(water(), OUTPUT.replace(old, new))


def test_units_provenance_and_csv(tmp_path: Path) -> None:
    study = water()
    assert BOHR_NM == pytest.approx(0.0529177210544, abs=1e-13)
    assert HARTREE_KJ_MOL == pytest.approx(2625.499639, abs=2e-6)
    raw = _parse(study, OUTPUT)
    with (
        patch.object(NWChem, "require"),
        patch.object(NWChem, "evaluate", return_value=raw),
    ):
        point = study.run(backend=NWChem(directory=tmp_path))
        with pytest.raises(FileExistsError):
            study.run(backend=NWChem(directory=tmp_path))
    assert point.energy.to(kJ_per_mol).value == pytest.approx(-196815.495223, abs=1e-6)
    assert point.forces[0][2].to(kJ_per_mol / nm).value == pytest.approx(
        -3026.94644277, abs=1e-7
    )
    assert point.atom_maps == (1, 2, 3)
    info = json.loads((tmp_path / "provenance.json").read_text())
    assert info["study_sha256"] == study.fingerprint
    assert info["version"] == "7.2.3"
    assert (
        info["sha256"]["input.nw"]
        == hashlib.sha256((tmp_path / "input.nw").read_bytes()).hexdigest()
    )
    file = point.export_csv(tmp_path / "data.csv")
    with file.open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 10 and rows[0]["observable"] == "energy"
    assert rows[-1]["atom_id"] == "3" and rows[-1]["unit"] == "kJ/mol/nm"
    with pytest.raises(FileExistsError):
        point.export_csv(file)


def test_incomplete_gradient(tmp_path: Path) -> None:
    with (
        patch.object(PySCF, "require"),
        patch.object(PySCF, "evaluate", return_value=ElectronicOutput("test", -10, ())),
        pytest.raises(ValueError, match="gradient"),
    ):
        water().run(backend=PySCF(tmp_path))
    assert not (tmp_path / "provenance.json").exists()


def test_pyscf_refuses_nonconvergence(tmp_path: Path) -> None:
    pytest.importorskip("pyscf")
    with (
        patch("pyscf.scf.hf.RHF.kernel", return_value=-74.0),
        pytest.raises(RuntimeError, match="did not converge"),
    ):
        water().run(backend=PySCF(tmp_path))
    assert not (tmp_path / "provenance.json").exists()


@pytest.mark.parametrize("method,basis", [("RHF", "STO-3G"), ("PBE0", "6-31G")])
def test_quantum_native(tmp_path: Path, method: str, basis: str) -> None:
    pytest.importorskip("pyscf")
    if not shutil.which("nwchem"):
        pytest.skip("Optional NWChem")
    study = water(method, basis)
    a = study.run(backend=PySCF(tmp_path / "a"))
    b = study.run(backend=NWChem(directory=tmp_path / "b"))
    for point in (a, b):
        provenance = json.loads((point.directory / "provenance.json").read_text())
        assert provenance["study_sha256"] == study.fingerprint
        assert provenance["converged"] and point.atom_maps == (1, 2, 3)
        assert any(p.endswith(".log") for p in provenance["sha256"])
    assert abs((a.energy - b.energy).value) < 0.001
    for fa, fb in zip(a.forces, b.forces, strict=True):
        assert max(abs((x - y).value) for x, y in zip(fa, fb, strict=True)) < 0.05


@pytest.mark.parametrize("engine", ["PySCF", "NWChem"])
def test_negative_derivative(tmp_path: Path, engine: str) -> None:
    if engine == "PySCF":
        pytest.importorskip("pyscf")
    elif not shutil.which("nwchem"):
        pytest.skip("Optional NWChem")
    plan = water()

    def calculate(shift: float) -> Any:
        atoms = list(plan.molecule.atoms)
        atoms[0] = Atom("O", (0 * nm, 0 * nm, shift * nm))
        folder = tmp_path / str(shift)
        backend = PySCF(folder) if engine == "PySCF" else NWChem(directory=folder)
        return replace(plan, molecule=Molecule(atoms)).run(backend=backend)

    h = 1e-6
    reference = calculate(0)
    fd = (calculate(-h).energy.value - calculate(h).energy.value) / (2 * h)
    assert abs(reference.forces[0][2].value - fd) < 0.04
