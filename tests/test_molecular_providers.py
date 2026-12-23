"""Checked electronic inputs, native water regressions and strict file contracts."""

from __future__ import annotations

import json
import os
import shutil
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import (
    CP2K,
    Atom,
    DFTBPlus,
    Molecule,
    Psi4,
    PySCF,
    QuantumEspresso,
    QuantumStudy,
    nm,
)
from kidepolku.dftbplus import parse as parse_dftb
from kidepolku.espresso import parse as parse_qe
from kidepolku.psi4_backend import parse as parse_psi
from kidepolku.quantum import BOHR_NM


def water(method: str, basis: str | None = None, delta: float = 0.0) -> QuantumStudy:
    atoms = [
        Atom(s, (x * BOHR_NM * nm, y * BOHR_NM * nm, 0 * nm))
        for s, x, y in [("O", 0.0, 0.0), ("H", 1.8 + delta, 0.0), ("H", -0.4, 1.77)]
    ]
    return Molecule(atoms).quantum(method=method, basis=basis, charge=0, multiplicity=1)


def test_native_profiles_are_distinct() -> None:
    with patch("subprocess.run") as launch:
        qe = water("PBE", "PW-PAW-50RY")
        cp = water("PBE", "DZVP-MOLOPT-GTH")
        assert qe.fingerprint != cp.fingerprint
        assert qe.active_electrons == 8
        text = qe.translate(backend=QuantumEspresso())
        assert "assume_isolated='mt'" in text and "O.pbe-kjpaw.UPF" in text
        assert "ecutwfc=50.0" in text and "K_POINTS gamma" in text
        assert "O 11.000000000000000" in text
        with pytest.raises(ValueError, match="QuantumEspresso"):
            qe.translate(backend=CP2K())
        with pytest.raises(ValueError, match="CP2K"):
            cp.translate(backend=QuantumEspresso())
        with pytest.raises(ValueError, match="4.5"):
            water("PBE", "PW-PAW-50RY", 3.0).translate(backend=QuantumEspresso())
        tight = water("SCC-DFTB")
        deck = tight.translate(backend=DFTBPlus())
        assert "3 C\nO H" in deck and f"{1.8 * BOHR_NM * 10:.15f}" in deck
        assert tight.parameters["parameter_set"] == "mio-1-1"
        assert tight.active_electrons == 8
        with pytest.raises(ValueError, match="DFTBPlus"):
            tight.translate(backend=Psi4())
        psi = water("RHF", "6-31G").translate(backend=Psi4())
        assert "units bohr" in psi and "no_reorient" in psi and "basis 6-31g" in psi
        with pytest.raises(ValueError, match="RHF"):
            water("PBE0", "STO-3G").translate(backend=Psi4())
        launch.assert_not_called()


@pytest.mark.parametrize(("method", "basis"), [("SCC-DFTB", None), ("PBE", "PW-PAW-50RY")])
def test_no_unpinned_parameter_fallback(
    tmp_path: Path, method: str, basis: str | None
) -> None:
    study = water(method, basis)
    out = tmp_path / "not-started"
    backend = (
        DFTBPlus(executable="python", data_dir=tmp_path, directory=out)
        if basis is None
        else QuantumEspresso(executable="python", data_dir=tmp_path, directory=out)
    )
    with patch("subprocess.run") as launch:
        with pytest.raises(FileNotFoundError, match="Missing parameter"):
            study.run(backend=backend)
        for name in ("O-O.skf", "O.pbe-kjpaw.UPF", "H-H.skf"):
            (tmp_path / name).write_text("wrong")
        with pytest.raises(ValueError, match="SHA-256"):
            study.run(backend=backend)
        assert not out.exists()
        launch.assert_not_called()
    with pytest.raises(ValueError, match="only supports"):
        Molecule([Atom("F"), Atom("H", (0.1 * nm, 0 * nm, 0 * nm))]).quantum(
            method=method, basis=basis, charge=0, multiplicity=1
        )


def test_ry_force_sign_and_atom_check() -> None:
    job = water("PBE", "PW-PAW-50RY")
    text = """Program PWSCF v.6.7MaX
lattice parameter (alat)  = 22.0000 a.u.
number of electrons = 8.00
Exchange-correlation= SLA PW PBX PBC
Assuming isolated system, Martyna-Tuckerman method
 1 O tau( 1) = ( 0.5000000 0.5000000 0.5000000 )
 2 H tau( 2) = ( 0.5818182 0.5000000 0.5000000 )
 3 H tau( 3) = ( 0.4818182 0.5804545 0.5000000 )
! total energy = -44.00947296 Ry
convergence has been achieved in 15 iterations
Forces acting on atoms (cartesian axes, Ry/au):
 atom 1 type 1 force = -0.03068242 -0.01692318 0
 atom 2 type 2 force =  0.04433209 -0.00790843 0
 atom 3 type 2 force = -0.01364968  0.02483162 0
 Total force = 0.063707
 JOB DONE.
"""
    point = parse_qe(job, text)
    assert point.energy == -44.00947296 / 2
    assert point.gradient[1][0] == -0.04433209 / 2
    for marker in [
        "JOB DONE.",
        "convergence has",
        "Ry/au",
        "0.5818182",
        "atom 2 type 2",
        "Martyna-Tuckerman",
        "PBC",
        "8.00",
        "22.0000",
        "0.04433209",
    ]:
        with pytest.raises(ValueError):
            parse_qe(job, text.replace(marker, "bad"))


def test_scc_checks_two_outputs_and_geometry() -> None:
    job = water("SCC-DFTB")
    log = "|  DFTB+ development version (commit: 1bab38f)\nDFTB+ running times"
    tag = """total_energy        :real:0:
 -4.1
number_of_electrons :real:1:1
 8.000
forces              :real:2:3,3
 0.12 0 0
 -0.12 0 0
 0 0 0
"""
    detail = "SCC converged\nTotal energy: -4.1 H\nTotal Forces\n1 0.12 0 0\n2 -0.12 0 0\n3 0 0 0"
    echo = job.translate(backend=DFTBPlus())
    assert parse_dftb(job, log, tag, detail, echo).gradient[0][0] == -0.12
    for bad in (
        tag + tag,
        tag.replace("8.000", "9"),
        tag.replace("0.12", "0.11"),
        tag.replace("2:3,3", "2:3,2"),
    ):
        with pytest.raises(ValueError):
            parse_dftb(job, log, bad, detail, echo)
    with pytest.raises(ValueError, match="GenFormat"):
        parse_dftb(job, log, tag, detail, echo.replace("O H", "H O"))
    with pytest.raises(ValueError, match="SCC"):
        parse_dftb(job, log, tag, detail.replace("SCC converged", "failed"), echo)


def test_psi_checks_against_wavefunction() -> None:
    job = water("RHF", "STO-3G")
    log = "@RHF Final Energy: -75.0\nPsi4 exiting successfully"
    data = dict(
        version="1.3.2",
        basis="STO-3G",
        alpha=5,
        beta=5,
        energy=-75.0,
        gradient=[[0.0, 0.0, 0.0]] * 3,
        symbols=["O", "H", "H"],
        coords=[p for _, p in job.centers],
    )
    assert parse_psi(job, log, json.dumps(data)).energy == -75.0
    cases: list[dict[str, object]] = [
        dict(alpha=6),
        dict(energy=-74.0),
        dict(gradient=[[0]]),
        dict(symbols=["H", "H", "O"]),
        dict(coords=[[0, 0, 0]] * 3),
        dict(basis="6-31G"),
    ]
    for bad in cases:
        with pytest.raises(ValueError):
            parse_psi(job, log, json.dumps(dict(data, **bad)))
    with pytest.raises(ValueError):
        parse_psi(job, "", json.dumps(data))


@pytest.mark.skipif(not shutil.which("psi4"), reason="Optional Psi4")
@pytest.mark.parametrize("basis", ["STO-3G", "6-31G"])
def test_real_psi4_vs_pyscf(tmp_path: Path, basis: str) -> None:
    pytest.importorskip("pyscf")
    job = water("RHF", basis)
    p = job.run(backend=Psi4(directory=tmp_path / "psi"))
    q = job.run(backend=PySCF(directory=tmp_path / "py"))
    assert p.energy.value == pytest.approx(q.energy.value, abs=1e-6)
    for a, b in zip(p.forces, q.forces, strict=True):
        assert [x.value for x in a] == pytest.approx([y.value for y in b], abs=0.001)


@pytest.mark.skipif(
    not shutil.which("dftb+") or not os.getenv("KIDEPOLKU_DFTB_SK"),
    reason="Optional DFTB+ and mio-1-1",
)
def test_real_dftb_derivative(tmp_path: Path) -> None:
    h = 0.0001
    points = [
        water("SCC-DFTB", delta=d).run(backend=DFTBPlus(directory=tmp_path / str(i)))
        for i, d in enumerate((-h, 0.0, h))
    ]
    fd = (points[0].energy.value - points[2].energy.value) / (2 * h * BOHR_NM)
    assert points[1].energy.value == pytest.approx(-10704.685, abs=0.02)
    assert points[1].forces[1][0].value == pytest.approx(fd, abs=0.01)


@pytest.mark.skipif(
    not shutil.which("pw.x") or not os.getenv("KIDEPOLKU_QE_PSEUDO"),
    reason="Optional PWscf and PAW files",
)
def test_real_qe(tmp_path: Path) -> None:
    point = water("PBE", "PW-PAW-50RY").run(backend=QuantumEspresso(directory=tmp_path))
    assert point.energy.value == pytest.approx(-57773.4277, abs=0.05)
    assert point.forces[1][0].value == pytest.approx(1099.7628, abs=0.5)
