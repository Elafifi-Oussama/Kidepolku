"""Native semiempirical checks and a synthetic ORCA file contract."""

from __future__ import annotations

import json
import shutil
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import MOPAC, ORCA, XTB, Atom, Molecule, PySCF, QuantumStudy, TBLite, nm
from kidepolku.mopac import parse as parse_pm7
from kidepolku.orca import parse as parse_orca
from kidepolku.quantum import BOHR_NM
from kidepolku.xtb import _check_torque


def water(method: str, delta: float = 0.0, offset: float = 0.0) -> QuantumStudy:
    atoms = [
        Atom(s, (x * nm, y * nm, 0 * nm))
        for s, x, y in [
            ("O", 0.0, 0.0),
            ("H", 0.0968 + delta, offset),
            ("H", -0.0212, 0.0948),
        ]
    ]
    return Molecule(atoms).quantum(method=method, charge=0, multiplicity=1)


def test_translation_and_no_substitution(tmp_path: Path) -> None:
    job = water("GFN1-xTB")
    assert job.active_electrons == 8
    request = json.loads(job.translate(backend=TBLite()))
    assert request["numbers"] == [8, 1, 1]
    assert request["positions_bohr"][1][0] == pytest.approx(0.0968 / BOHR_NM)
    assert request["temperature_hartree"] == pytest.approx(0.0009500435, rel=1e-6)
    assert "0.96800000000000 1" in water("PM7").translate(backend=MOPAC())
    mismatches: list[tuple[str, XTB | TBLite | PySCF | ORCA | MOPAC]] = [
        ("GFN1-xTB", XTB()),
        ("PM7", TBLite()),
        ("PM7", PySCF()),
        ("GFN2-xTB", ORCA()),
        ("GFN2-xTB", MOPAC()),
    ]
    for method, backend in mismatches:
        with pytest.raises(ValueError):
            water(method).translate(backend=backend)
    with pytest.raises(ValueError, match="basis"):
        job.molecule.quantum(method="PM7", basis="6-31G", charge=0, multiplicity=1)
    with pytest.raises(ValueError, match="neutral"):
        job.molecule.quantum(method="PM7", charge=2, multiplicity=1)
    with pytest.raises(FileNotFoundError):
        water("PM7").run(
            backend=MOPAC(executable=str(tmp_path / "missing"), directory=tmp_path)
        )
    assert not list(tmp_path.iterdir())


def test_orca_explicit_install_and_synthetic_contract(tmp_path: Path) -> None:
    job = water("GFN1-xTB").molecule.quantum(
        method="RHF", basis="STO-3G", charge=0, multiplicity=1
    )
    assert "RHF STO-3G TightSCF EnGrad Bohrs\n* xyz 0 1" in job.translate(backend=ORCA())
    with (
        patch("subprocess.run") as launch,
        pytest.raises(FileNotFoundError, match="KIDEPOLKU_ORCA"),
    ):
        job.run(backend=ORCA(executable="orca", directory=tmp_path))
    launch.assert_not_called()
    log = "Program Version 6.1.0\nSCF CONVERGED AFTER 9 CYCLES\nFINAL SINGLE POINT ENERGY -74.00\nORCA TERMINATED NORMALLY"
    data = "# atoms\n3\n# energy\n-74\n# gradient\n" + "0.01\n" * 9 + "# positions\n"
    data += "\n".join(
        f"{n} {x} {y} {z}" for n, (_, (x, y, z)) in zip([8, 1, 1], job.centers, strict=True)
    )
    out = parse_orca(job, log, data)
    assert out.energy == -74.0 and out.gradient[2][1] == 0.01
    for bad in (
        log + log,
        log.replace("CONVERGED", "NOT CONVERGED"),
        log.replace("6.1", "5.0"),
        log.replace("NORMALLY", ""),
        log.replace("-74", "-76"),
    ):
        with pytest.raises(ValueError):
            parse_orca(job, bad, data)
    for wrong in (
        data.replace("8 0.0", "1 0.0"),
        data.replace("0.01", "nan"),
        data + "\n0",
        data.replace("8 0.0", "8 1.0"),
    ):
        with pytest.raises(ValueError):
            parse_orca(job, log, wrong)


def test_isolated_gradient_torque_guard() -> None:
    zero = (0.0, 0.0, 0.0)
    _check_torque(water("GFN2-xTB"), (zero, zero, zero))
    with pytest.raises(ValueError, match="torque"):
        _check_torque(water("GFN2-xTB"), ((0.0, -0.0076, 0.0), (0.0, 0.0076, 0.0), zero))


@pytest.mark.parametrize(
    ("method", "expected"),
    [("GFN1-xTB", -15144.473), ("GFN2-xTB", -13311.208), ("PM7", -241.172)],
)
def test_native_energy_and_force(tmp_path: Path, method: str, expected: float) -> None:
    if method == "PM7":
        if not shutil.which("mopac"):
            pytest.skip("Optional OpenMOPAC")
    else:
        pytest.importorskip("tblite.interface")

    def point(label: str, d: float) -> float:
        backend = (
            MOPAC(directory=tmp_path / label)
            if method == "PM7"
            else TBLite(directory=tmp_path / label)
        )
        result = water(method, d).run(backend=backend)
        return result.energy.value

    h = 1e-6
    numerical = (point("minus", -h) - point("plus", h)) / (2 * h)
    job = water(method)
    driver = (
        MOPAC(directory=tmp_path / "base")
        if method == "PM7"
        else TBLite(directory=tmp_path / "base")
    )
    p = job.run(backend=driver)
    assert p.energy.value == pytest.approx(expected, abs=0.02)
    assert p.forces[1][0].value == pytest.approx(numerical, abs=0.05)
    if method == "PM7":
        assert p.energy_kind == "heat_of_formation"
        assert "heat_of_formation," in p.export_csv(tmp_path / "heat.csv").read_text()
        assert "total_energy" not in (p.directory / "electronic.json").read_text()
        log = (p.directory / "point.out").read_text()
        aux = (p.directory / "point.aux").read_text()
        for bad in [
            aux.replace("METHOD=PM7", "METHOD=PM6"),
            aux.replace("ATOM_EL", "LOSS"),
            aux.replace("GRADIENTS:", "OTHER:"),
            aux + aux,
        ]:
            with pytest.raises(ValueError):
                parse_pm7(job, log, bad)
        with pytest.raises(ValueError):
            parse_pm7(job, "", aux)


def test_gfn2_native_crosscheck(tmp_path: Path) -> None:
    pytest.importorskip("tblite.interface")
    if not shutil.which("xtb"):
        pytest.skip("Optional xTB")
    study = water("GFN2-xTB", offset=0.0001)
    left = study.run(backend=TBLite(directory=tmp_path / "tblite"))
    right = study.run(backend=XTB(directory=tmp_path / "xtb"))
    assert left.energy.value == pytest.approx(right.energy.value, abs=0.001)
    for a, b in zip(left.forces, right.forces, strict=True):
        assert [x.value for x in a] == pytest.approx([y.value for y in b], abs=0.01)


def test_axis_aligned_water_reject_or_verify(tmp_path: Path) -> None:
    """Some xTB builds produce a spurious torque in this orientation."""
    if not shutil.which("xtb"):
        pytest.skip("Optional xTB")
    initial = water("GFN2-xTB")
    try:
        p = initial.run(backend=XTB(directory=tmp_path / "axis"))
    except ValueError as exc:
        assert "net torque" in str(exc)
        assert (tmp_path / "axis/gradient").exists()
        assert not (tmp_path / "axis/provenance.json").exists()
    else:
        h = 1e-6
        left = water("GFN2-xTB", offset=-h).run(backend=XTB(directory=tmp_path / "left"))
        right = water("GFN2-xTB", offset=h).run(backend=XTB(directory=tmp_path / "right"))
        expected = (left.energy.value - right.energy.value) / (2 * h)
        assert p.forces[1][1].value == pytest.approx(expected, abs=0.01)
