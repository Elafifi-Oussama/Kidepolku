"""Translation checks, native GFN2-xTB gradients and geometry optimisation."""

import hashlib
import json
import math
import shutil
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import (
    XTB,
    Atom,
    Molecule,
    NWChem,
    PySCF,
    QuantumStudy,
    Substance,
    angstrom,
    kJ_per_mol,
    nm,
)
from kidepolku._optimization import _geometry
from kidepolku.xtb import _gradient, _summary

NATIVE = pytest.mark.skipif(not shutil.which("xtb"), reason="Optional xTB executable")


def water() -> QuantumStudy:
    return Substance("water").quantum(method="GFN2-xTB", charge=0, multiplicity=1)


def test_inputs_and_refusal_before_io(tmp_path: Path) -> None:
    study = water()
    backend = XTB("missing-xtb-kidepolku", tmp_path)
    assert (study.electrons, study.active_electrons) == (10, 8)
    with patch("subprocess.run") as launch:
        deck = study.translate(backend=backend)
        assert deck.startswith("$coord\n") and deck.endswith("$end\n")
        assert float(deck.splitlines()[2].split()[1]) == pytest.approx(
            -1.430522677312, abs=1e-10
        )
        assert backend.command(study)[2:5] == ("--gfn", "2", "--grad")
        assert backend.command(study, max_steps=60)[4:8] == (
            "--opt",
            "tight",
            "--cycles",
            "60",
        )
        with pytest.raises(FileNotFoundError, match="Install xTB"):
            study.run(backend=backend)
        with pytest.raises(FileNotFoundError):
            study.optimize(backend=backend)
        for driver in (PySCF(tmp_path), NWChem(directory=tmp_path)):
            with pytest.raises(ValueError, match="XTB"):
                study.run(backend=driver)
        with pytest.raises(ValueError, match="basis"):
            replace(study, basis="STO-3G")
        conventional = replace(study, method="RHF", basis="6-31G")
        with pytest.raises(ValueError, match="PySCF"):
            conventional.run(backend=backend)
        with pytest.raises(ValueError, match="GFN2"):
            conventional.optimize(backend=backend)
        for n in (False, 0, -1):
            with pytest.raises(ValueError, match="max_steps"):
                study.optimize(backend=backend, max_steps=n)
        launch.assert_not_called()
    assert not list(tmp_path.iterdir())


# Selected fields from a local 6.7.1 water evaluation.
LOG = """* xtb version 6.7.1 (unknown)
 : electronic temp. 300.0000000 K :
 : net charge 0 :
 *** convergence criteria satisfied after 9 iterations ***
 | TOTAL ENERGY -5.070364532471 Eh |
 normal termination of xtb
"""
META = {
    "method": "GFN2-xTB",
    "xtb version": "6.7.1 (unknown)",
    "total energy": -5.07036453,
    "number of electrons": 8,
    "number of unpaired electrons": 0,
}
GRAD = """$grad
 cycle = 1 SCF energy = -5.07036453247 |dE/dxyz| = 0.007336
 0 0 0 o
 0 -1.43052267731219 1.10926923590787 h
 0 1.43052267731219 1.10926923590787 h
 0 0 -3.1933171962722E-03
 0 4.3890022756158E-03 1.5966585981361E-03
 0 -4.3890022756158E-03 1.5966585981361E-03
$end
"""


def test_independent_output_checks() -> None:
    study = water()
    raw = json.dumps(META)
    version, energy = _summary(study, LOG, raw)
    assert version == "6.7.1" and energy == -5.070364532471
    assert _gradient(study, energy, GRAD)[0][2] < 0
    for log in (
        LOG + LOG,
        LOG.replace("normal", "abnormal"),
        LOG.replace("convergence criteria", "no criteria"),
        LOG.replace("charge 0", "charge 1"),
        LOG.replace("300.", "400."),
    ):
        with pytest.raises(ValueError):
            _summary(study, log, raw)
    for field in META:
        with pytest.raises(ValueError):
            _summary(study, LOG, json.dumps({**META, field: None}))
    for patch_text in (
        GRAD + GRAD,
        GRAD.replace(" o", " c"),
        GRAD.replace("0 0 0 o", "1 0 0 o"),
        GRAD.replace("0 0 -3.", "0 nan -3."),
        GRAD.replace("-5.070", "-5.040"),
        GRAD.replace("$end", ""),
    ):
        with pytest.raises(ValueError):
            _gradient(study, energy, patch_text)
    with pytest.raises(ValueError, match="identity"):
        _geometry(study, b"$coord\n0 0 0 c\n0 1 0 h\n0 -1 0 h\n$end")


def test_zero_exit_is_insufficient(tmp_path: Path) -> None:
    def fake(*args: object, **kwargs: object) -> object:
        (tmp_path / "xtb.log").write_text(
            "FAILED TO CONVERGE GEOMETRY OPTIMIZATION IN 1 ITERATIONS\nnormal termination of xtb\n"
        )
        (tmp_path / ".xtboptok").touch()
        return type("Exit", (), {"returncode": 0})()

    with (
        patch("subprocess.run", side_effect=fake),
        pytest.raises(RuntimeError, match="did not converge"),
    ):
        XTB(executable="python")._invoke(water(), tmp_path, 1)


@NATIVE
def test_too_few_cycles(tmp_path: Path) -> None:
    with pytest.raises(RuntimeError, match="converge|exited"):
        water().optimize(backend=XTB(directory=tmp_path), max_steps=1)
    assert (tmp_path / "optimization/xtb.log").exists()
    assert not (tmp_path / "optimized.xyz").exists()
    assert not (tmp_path / "provenance.json").exists()


@NATIVE
def test_native_gradient(tmp_path: Path) -> None:
    study = water()
    result = study.run(backend=XTB(directory=tmp_path / "center"))
    assert result.energy.to(kJ_per_mol).value == pytest.approx(-13312.240252, abs=2e-4)
    h = 1e-6

    def displaced(z: float) -> float:
        atoms = list(study.molecule.atoms)
        atoms[0] = Atom("O", (0 * nm, 0 * nm, z * nm))
        shifted = replace(study, molecule=Molecule(atoms))
        return shifted.run(backend=XTB(directory=tmp_path / str(z))).energy.value

    numerical = (displaced(-h) - displaced(h)) / (2 * h)
    assert abs(result.forces[0][2].to(kJ_per_mol / nm).value - numerical) < 0.01
    assert (result.directory / "gradient").is_file()
    assert (result.directory / "command.json").is_file()


@NATIVE
def test_native_optimization(tmp_path: Path) -> None:
    study = water()
    before = study.fingerprint
    result = study.optimize(backend=XTB(directory=tmp_path))
    assert study.fingerprint == before
    assert result.energy_change.to(kJ_per_mol).value == pytest.approx(-0.472348, abs=0.0002)
    assert result.energy == result.final.energy and result.forces == result.final.forces
    assert 0 < result.iterations <= 200
    assert result.export_csv(tmp_path / "result.csv").is_file()
    loaded = Molecule.from_file(tmp_path / "optimized.xyz", unit=angstrom)
    for a, b in zip(loaded.atoms, result.molecule.atoms, strict=True):
        assert (
            a.symbol == b.symbol
            and math.dist(a.coordinates_nm(), b.coordinates_nm()) < 1e-14
        )
    parent = json.loads((tmp_path / "provenance.json").read_text())
    assert parent["study_sha256"] == before and parent["converged"]
    assert parent["gradient_norm_hartree_per_bohr"] <= 8e-4
    for sub, digest in parent["component_provenance_sha256"].items():
        assert (
            hashlib.sha256((tmp_path / sub / "provenance.json").read_bytes()).hexdigest()
            == digest
        )
    with pytest.raises(FileExistsError):
        study.optimize(backend=XTB(directory=tmp_path))


def test_reject_ion_state_mismatch() -> None:
    ion = Molecule([Atom("O"), Atom("H", (0.1 * nm, 0 * nm, 0 * nm))]).quantum(
        method="GFN2-xTB", charge=-1, multiplicity=1
    )
    for field in ("", "$eht charge=1 unpaired=0\n", "$eht charge=-1 unpaired=2\n"):
        with pytest.raises(ValueError, match="charge"):
            _geometry(ion, f"$coord\n0 0 0 o\n0 0 1.8 h\n{field}$end".encode())
    result = _geometry(ion, b"$coord\n0 0 0 o\n0 0 1.8 h\n$eht charge=-1 unpaired=0\n$end")
    assert len(result.atoms) == 2


@NATIVE
@pytest.mark.parametrize("charge", [-1, 1])
def test_native_charged_structure(tmp_path: Path, charge: int) -> None:
    if charge < 0:
        atoms = [Atom("O"), Atom("H", (0.1 * nm, 0 * nm, 0 * nm))]
    else:
        atoms = [Atom("N")]
        for point in [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]:
            atoms.append(Atom("H", tuple(x * 0.06 * nm for x in point)))
    job = Molecule(atoms).quantum(method="GFN2-xTB", charge=charge, multiplicity=1)
    optimized = job.optimize(backend=XTB(directory=tmp_path))
    assert optimized.final_study.charge == charge
    assert len(optimized.molecule.atoms) == len(atoms)
    assert optimized.quantum(method="RHF", basis="6-31G").charge == charge
