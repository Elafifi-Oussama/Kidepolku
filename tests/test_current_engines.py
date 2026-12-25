"""Formats written by engine releases of 2025 and 2026, taken from native output."""

import os
import re
import shutil
from pathlib import Path

import pytest

from kidepolku import XTB, DFTBPlus, NWChem, Substance
from kidepolku._engine import native_error, native_text
from kidepolku.dftbplus import parse as parse_dftb
from kidepolku.quantum import QuantumStudy
from kidepolku.xtb import _gradient, _summary

XTB_68 = """$grad
  cycle =      0    SCF energy =    -5.07036453517   |dE/dxyz| =  0.007336
    0.00000000000000      0.00000000000000      0.00000000000000      o
    0.00000000000000     -1.43052267731219      1.10926923590787      h
    0.00000000000000      1.43052267731219      1.10926923590787      h
   2.1659819136602E-17  -1.3613513528271E-17  -3.1931582370934E-03
  -1.6285436971791E-17   4.3890785073281E-03   1.5965791185467E-03
  -5.3743821648105E-18  -4.3890785073281E-03   1.5965791185467E-03
$end
"""


def water(method: str) -> QuantumStudy:
    return Substance("water").quantum(method=method, charge=0, multiplicity=1)


@pytest.mark.parametrize("label", ["0", "1"])
def test_xtb_single_point_label(label: str) -> None:
    text = XTB_68.replace("cycle =      0", f"cycle =      {label}")
    rows = _gradient(water("GFN2-xTB"), -5.070364535166, text)
    assert rows[1][1] == pytest.approx(4.3890785073281e-03, rel=1e-12)
    for bad in ("cycle =      2", "cycle =      01"):
        with pytest.raises(ValueError, match="Inconsistent"):
            _gradient(
                water("GFN2-xTB"),
                -5.070364535166,
                XTB_68.replace("cycle =      0", bad),
            )


@pytest.mark.skipif(not shutil.which("xtb"), reason="xTB is not installed")
def test_xtb_json_from_windows(tmp_path: Path) -> None:
    """On Windows xTB 6.8 writes its own path without escaping the backslashes."""
    study = water("GFN2-xTB")
    study.run(backend=XTB(directory=tmp_path))
    log = next(tmp_path.glob("xtb*.log")).read_text()
    raw = (tmp_path / "xtbout.json").read_text()
    windows = re.sub(
        r'"program call": "[^"]*"',
        lambda _: r'"program call": "C:\Users\Aino\runtime\xtb.exe coord --gfn 2"',
        raw,
    )
    assert windows != raw
    assert _summary(study, log, windows) == _summary(study, log, raw)


def test_native_text_with_a_local_character_set(tmp_path: Path) -> None:
    path = tmp_path / "xtb.log"
    path.write_bytes(b"C:\\Users\\K\xe4ytt\xe4j\xe4\\xtb.exe\n| TOTAL ENERGY -5.07 Eh |\n")
    assert "TOTAL ENERGY -5.07" in native_text(path)


def test_dftb_26_energy_tag() -> None:
    """DFTB+ 26.1 reports the Mermin energy, equal to the total at 0 K."""
    job = water("SCC-DFTB")
    log = "|  DFTB+ release 26.1\nDFTB+ running times"
    tag = """mermin_energy       :real:0:
 -4.0775830130103
number_of_electrons :real:1:1
 8.0
forces              :real:2:3,3
 0.12 0 0
 -0.12 0 0
 0 0 0
"""
    detail = (
        "SCC converged\nTotal energy: -4.0775830130 H\nTotal Forces\n"
        "1 0.12 0 0\n2 -0.12 0 0\n3 0 0 0"
    )
    echo = job.translate(backend=DFTBPlus())
    assert parse_dftb(job, log, tag, detail, echo).energy == -4.0775830130103
    with pytest.raises(ValueError, match="mismatch"):
        parse_dftb(job, log, tag.replace("-4.07", "-4.08"), detail, echo)
    with pytest.raises(ValueError, match="total_energy"):
        parse_dftb(job, log, tag.replace("mermin", "band"), detail, echo)


def test_nwchem_finds_its_own_basis(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Conda builds keep the basis library beside the executable without exporting it."""
    binary = tmp_path / "bin" / "nwchem"
    library = tmp_path / "share" / "nwchem" / "libraries"
    library.mkdir(parents=True)
    (library / "sto-3g").write_text("basis")
    binary.parent.mkdir()
    binary.write_text("")
    monkeypatch.delenv("NWCHEM_BASIS_LIBRARY", raising=False)
    found = NWChem()._environment(str(binary), "sto-3g")
    assert found["NWCHEM_BASIS_LIBRARY"] == str(library) + os.sep
    assert "NWCHEM_BASIS_LIBRARY" not in NWChem()._environment(str(binary), "6-31g")
    monkeypatch.setenv("NWCHEM_BASIS_LIBRARY", "/chosen/")
    assert (
        NWChem()._environment(str(binary), "sto-3g")["NWCHEM_BASIS_LIBRARY"] == "/chosen/"
    )


def test_native_error_is_quoted(tmp_path: Path) -> None:
    log = tmp_path / "screen.txt"
    log.write_text(
        "LAMMPS\nERROR: Unrecognized dihedral style 'fourier' is part of the "
        "EXTRA-MOLECULE package\nLast command: dihedral_style fourier\n"
    )
    assert "EXTRA-MOLECULE" in native_error(log)
    log.write_text("Fatal error:\nThe box is too small\n\nFor more information\n")
    assert native_error(log) == " Engine message: The box is too small"
    # A loader message has no marker, but it is the only explanation.
    log.write_text("start\nlibfoo.so.1: cannot open shared object file\n\n")
    assert native_error(log) == " Last line: libfoo.so.1: cannot open shared object file"
    log.write_text("")
    assert native_error(log) == ""
    assert native_error(tmp_path / "missing") == ""
    log.write_text("ERROR: " + "x" * 900)
    assert len(native_error(log)) < 340
    assert not re.search(r"[\x00-\x08]", native_error(log))
