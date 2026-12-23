"""One real CP2K 2025.1 water calculation, reduced to the checked output fields."""

import json
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import CP2K, XTB, Atom, Molecule, NWChem, PySCF, QuantumStudy, Substance, nm
from kidepolku.cp2k import _parse
from kidepolku.quantum import BOHR_NM, HARTREE_KJ_MOL


def water() -> QuantumStudy:
    atoms = [
        Atom(symbol, (x * BOHR_NM * nm, y * BOHR_NM * nm, 0 * nm))
        for symbol, x, y in (("O", 0.0, 0.0), ("H", 1.43, 1.10), ("H", -1.43, 1.10))
    ]
    return Molecule(atoms).quantum(
        method="PBE", basis="DZVP-MOLOPT-GTH", charge=0, multiplicity=1
    )


_OUTPUT = """CP2K| version string: CP2K version 2025.1
DFT| Spin restricted Kohn-Sham (RKS) calculation RKS
DFT| Multiplicity 1
DFT| Charge 0
FUNCTIONAL| PBE:
QS| Method: GPW
QS| Density cutoff [a.u.]: 200.0
QS| Relative density cutoff [a.u.]: 25.0
1. Atomic kind: O Number of atoms: 1
Orbital Basis Set DZVP-MOLOPT-GTH
GTH Potential information for GTH-PBE-q6
2. Atomic kind: H Number of atoms: 2
Orbital Basis Set DZVP-MOLOPT-GTH
GTH Potential information for GTH-PBE-q1
POISSON| Solver WAVELET
POISSON| Periodicity NONE
MODULE QUICKSTEP: ATOMIC COORDINATES IN ANGSTROM

Atom Kind Element X Y Z Z(eff) Mass
1 1 O 8 6.350127 6.350127 6.350127 6.0000 15.9994
2 2 H 1 7.106850 6.932221 6.350127 1.0000 1.0079
3 2 H 1 5.593403 6.932221 6.350127 1.0000 1.0079

Number of electrons: 8
*** SCF run converged in 21 steps ***
ENERGY| Total FORCE_EVAL ( QS ) energy [hartree] -17.220609123675221
FORCES| Atomic forces [hartree/bohr]
FORCES| Atom x y z |f|
FORCES| 1 8.92813836E-10 -2.11432368E-02 8.74644056E-10 2.11432368E-02
FORCES| 2 1.34246185E-02 1.04924700E-02 6.78989409E-11 1.70385536E-02
FORCES| 3 -1.34246188E-02 1.04924701E-02 -2.27578675E-10 1.70385539E-02
FORCES| Sum 5.37193304E-10 -1.58296668E-04 7.14964322E-10
FORCES| Total atomic force 1.58296668E-04
PROGRAM ENDED AT
"""


def test_profile_and_forces(tmp_path: Path) -> None:
    study = water()
    assert study.electrons == 10 and study.active_electrons == 8
    assert study.parameters["potentials"] == dict(O="GTH-PBE-q6", H="GTH-PBE-q1")
    deck = study.translate(backend=CP2K())
    assert deck.count("PERIODIC NONE") == 2 and "WAVELET" in deck
    assert "O 12.0 12.0 12.0" in deck and "H 13.43 13.1 12.0" in deck
    assert "CUTOFF [Ry] 400" in deck and "UNIT bohr" in deck
    raw = _parse(study, _OUTPUT)
    assert raw.version == "2025.1"
    with patch.object(CP2K, "require"), patch.object(CP2K, "evaluate", return_value=raw):
        point = study.run(backend=CP2K(directory=tmp_path))
    assert point.energy.value == pytest.approx(-17.220609123675221 * HARTREE_KJ_MOL)
    assert point.forces[1][0].value == pytest.approx(
        0.0134246185 * HARTREE_KJ_MOL / BOHR_NM
    )
    assert point.forces[0][1].value < 0
    data = json.loads((tmp_path / "provenance.json").read_text())
    assert data["study_sha256"] == study.fingerprint and "input.inp" in data["sha256"]


@pytest.mark.parametrize(
    ("field", "bad"),
    [
        ("PROGRAM ENDED AT", ""),
        ("SCF run converged", "SCF run NOT converged"),
        ("PBE:", "PBE0:"),
        ("GTH-PBE-q6", "GTH-PBE-q4"),
        ("DZVP", "SZV"),
        ("GPW", "GAPW"),
        ("Multiplicity 1", "Multiplicity 3"),
        ("Charge 0", "Charge 1"),
        ("200.0", "150.0"),
        ("Periodicity NONE", "Periodicity XYZ"),
        ("electrons: 8", "electrons: 10"),
        ("1 1 O", "1 1 C"),
        ("7.106850", "7.108850"),
        ("hartree/bohr", "eV/angstrom"),
        ("FORCES| 2", "FORCES| 3"),
        ("1.34246185E-02", "nan"),
        ("-17.220609123675221", "inf"),
        ("1.70385536E-02", "1.2"),
    ],
)
def test_bad_result(field: str, bad: str) -> None:
    with pytest.raises(ValueError):
        _parse(water(), _OUTPUT.replace(field, bad))


def test_no_fallback(tmp_path: Path) -> None:
    study = water()
    for backend in (PySCF(), NWChem(), XTB()):
        with pytest.raises(ValueError, match="CP2K"):
            study.translate(backend=backend)
    for provider in (PySCF(), NWChem()):
        with pytest.raises(ValueError, match="CP2K"):
            provider.translate(study)
    with pytest.raises(ValueError, match="neutral"):
        replace(study, charge=2)
    with pytest.raises(ValueError, match="basis"):
        replace(study, basis="STO-3G")
    with pytest.raises(ValueError, match="PySCF"):
        Substance("water").quantum(
            method="PBE0", basis="6-31G", charge=0, multiplicity=1
        ).run(backend=CP2K())
    with pytest.raises(FileNotFoundError, match="CP2K"):
        study.run(backend=CP2K("missing-quantum-engine-kidepolku", tmp_path / "unused"))
    with (
        patch("kidepolku.cp2k.shutil.which", return_value="cp2k"),
        pytest.raises(FileNotFoundError, match="CP2K_DATA_DIR"),
    ):
        study.run(backend=CP2K(directory=tmp_path / "unused", data_dir=tmp_path))
    assert not (tmp_path / "unused").exists()


def test_force_against_finite_difference() -> None:
    # Independent CP2K runs with H(2) at x=13.429 and 13.431 bohr, same grid.
    minus, plus = -17.220595500613939, -17.220622350144808
    force = -_parse(water(), _OUTPUT).gradient[1][0]
    assert force == pytest.approx(-(plus - minus) / 0.002, abs=2e-7)
