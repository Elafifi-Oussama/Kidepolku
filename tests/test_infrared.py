"""IR intensity, normal-coordinate and local engine preflight regression tests."""

import csv
import hashlib
import json
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch
from xml.etree import ElementTree

import pytest

from kidepolku import (
    PySCF,
    QuantumStudy,
    Substance,
    g_per_mol,
    km_per_mol,
)
from kidepolku.infrared import _project
from kidepolku.quantum import ElectronicOutput
from kidepolku.studio._server import Session


def water() -> QuantumStudy:
    return Substance("water").quantum(
        method="RHF", basis="STO-3G", charge=0, multiplicity=1
    )


def test_options_preserve_request_without_executing() -> None:
    study = water()
    with patch("subprocess.Popen") as start, patch.object(QuantumStudy, "run") as run:
        choices = study.engines_for("infrared")
        assert {x.engine for x in choices} == {"PySCF", "Psi4"}
        assert all(x.method == "RHF" and x.basis == "STO-3G" for x in choices)
        assert all(
            x.displaced_gradients == 18 and "7 Gaussian" in x.workload for x in choices
        )
        for option in replace(study, basis="6-31G").engines_for("frequencies"):
            assert "13 Gaussian" in option.workload
        assert all(x.displaced_gradients == 0 for x in study.engines_for("optimize"))
        assert {x.engine for x in study.engines_for("point")} == {
            "PySCF",
            "Psi4",
            "NWChem",
            "ORCA",
        }
        assert not replace(study, method="PBE0").engines_for("infrared")
        assert not any(
            x.available for x in replace(study, charge=2).engines_for("infrared")
        )
        with pytest.raises(ValueError, match="Choose"):
            study.engines_for("unknown")
        start.assert_not_called()
        run.assert_not_called()


def test_options_report_missing_requirements_and_restrict_model() -> None:
    mol = water().molecule
    with (
        patch("kidepolku._discovery.find_spec", return_value=None),
        patch("shutil.which", return_value=None),
    ):
        rows = mol.engines_for("infrared")
    assert len(rows) == 6
    assert {x.engine for x in rows} == {"PySCF", "Psi4", "DFTBPlus", "TBLite"}
    assert all(not x.available and x.reason for x in rows)
    assert all(x.method != "GFN1-xTB" for x in rows)
    assert any(x.method == "GFN1-xTB" for x in mol.engines_for("frequencies"))
    assert any(x.engine == "XTB" for x in mol.engines_for("optimize"))
    with (
        patch("kidepolku.engine_choice.find_spec", return_value=None),
        patch("kidepolku._discovery.find_spec", return_value=True),
    ):
        assert any("vibrations" in x.reason for x in water().engines_for("infrared"))


def test_known_dipole_derivative_and_invariances() -> None:
    np = pytest.importorskip("numpy")
    # Two equal masses with opposite unit effective charges. One axial stretch.
    mode = np.array([[[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]]]) / np.sqrt(2)
    jacobian = np.hstack([np.eye(3), -np.eye(3)])
    for directions in (mode, -mode, mode[:, :, [1, 2, 0]]):
        lines, error = _project(np, jacobian, directions)
        assert error == 0.0
        assert lines[0] == pytest.approx(2 * 974.88011, abs=0.0001)
    assert _project(np, 0 * jacobian, mode)[0][0] == 0.0
    jacobian[0, 0] += 0.0002
    with pytest.raises(ValueError, match="translation"):
        _project(np, jacobian, mode)


def test_bad_dipole_rejected() -> None:
    with pytest.raises(ValueError, match="dipole"):
        ElectronicOutput("test", 0.0, (), (0.0, 0.0, float("nan")))


def test_water_vectors_and_ir_against_native_psi4(tmp_path: Path) -> None:
    pytest.importorskip("pyscf")
    np = pytest.importorskip("numpy")
    opt = water().optimize(backend=PySCF(tmp_path))
    modes = opt.frequencies()
    vectors = np.array(modes.vectors)
    mass = np.array([v.to(g_per_mol).value for v in modes.masses])
    points = np.array([p for _, p in opt.final_study.centers])
    assert vectors.shape == (3, 3, 3)
    np.testing.assert_allclose(
        np.einsum("iak,jak,a->ij", vectors, vectors, mass), np.eye(3), atol=1e-12
    )
    np.testing.assert_allclose(np.einsum("iak,a->ik", vectors, mass), 0.0, atol=1e-12)
    np.testing.assert_allclose(
        np.einsum("iak,a->ik", np.cross(points, vectors), mass), 0.0, atol=1e-12
    )
    with patch.object(QuantumStudy, "run") as run:
        spectrum = modes.infrared_spectrum()
        run.assert_not_called()
    # Independent native Psi4 frequency('scf') on this endpoint, see docs/INFRARED.md.
    expected = [7.23762263, 44.28717912, 29.97220895]
    assert [v.to(km_per_mol).value for v in spectrum.intensities] == pytest.approx(
        expected, abs=0.005
    )
    assert spectrum.wavenumbers == modes.wavenumbers
    meta = json.loads((spectrum.directory / "provenance.json").read_text())
    assert meta["max_translation_residual_e"] < 1e-4
    assert (
        meta["frequencies_provenance_sha256"]
        == hashlib.sha256((modes.directory / "provenance.json").read_bytes()).hexdigest()
    )
    for name in ("infrared.svg", "infrared.csv"):
        assert (
            hashlib.sha256((spectrum.directory / name).read_bytes()).hexdigest()
            == meta["sha256"][name]
        )
    svg = spectrum.plot(tmp_path / "spectrum.svg")
    assert spectrum.plot().read_bytes() == svg.read_bytes()
    assert len(ElementTree.parse(svg).findall(".//{*}path/{*}title")) == 3
    with spectrum.export_csv(tmp_path / "lines.csv").open() as stream:
        assert [
            float(row["intensity_km_mol^-1"]) for row in csv.DictReader(stream)
        ] == pytest.approx(expected, abs=0.005)
    with pytest.raises(FileExistsError):
        spectrum.plot(svg)
    with pytest.raises(ValueError, match="Modes"):
        replace(modes, vectors=modes.vectors[::-1]).infrared_spectrum()
    point = modes.directory / "atom-1-x-plus"
    (point / "electronic.json").write_text("{}")
    with pytest.raises(ValueError, match="electronic output"):
        modes.infrared_spectrum()
    (point / "provenance.json").write_text("{}")
    with pytest.raises(ValueError, match="Gradient provenance"):
        modes.infrared_spectrum()
    (modes.directory / "provenance.json").write_text("{}")
    with pytest.raises(ValueError, match="harmonic record"):
        modes.infrared_spectrum()


def test_studio_ir_options_and_recording(tmp_path: Path) -> None:
    pytest.importorskip("rdkit")
    pytest.importorskip("tblite.interface")
    pytest.importorskip("scipy")
    session = Session(tmp_path / "runs", None, True)
    try:
        g = session.dispatch("view", dict(key="962", seed=42))
        request = dict(key="962", geometry=g["sha256"])
        options = session.dispatch("options", dict(**request, seed=42, task="infrared"))[
            "options"
        ]
        assert len(options) == 6 and not session.pending and not session.runs
        settings = dict(
            engine="TBLite", method="GFN1-xTB", basis=None, kind="infrared", seed=42
        )
        with pytest.raises(ValueError, match="GFN1"):
            session.dispatch("review", dict(**request, cid=962, settings=settings))
        assert not session.pending
        settings["method"] = "GFN2-xTB"
        preview = session.dispatch("review", dict(**request, cid=962, settings=settings))
        assert "modes.infrared_spectrum()" in preview["code"]
        reply = session.dispatch("run", dict(ticket=preview["ticket"], cid=962))
        data = session.runs[reply["id"]].result(timeout=60)
        assert data["results"]["intensities"] == pytest.approx(
            [133.2583, 6.7628, 16.6642], abs=0.02
        )
        assert len(data["results"]["mode_vectors"]) == 3
        assert data["csv"].startswith("mode,wavenumber_cm^-1,intensity_km_mol^-1")
        assert (
            data["provenance"]["infrared"]["intensities_km_per_mol"]
            == data["results"]["intensities"]
        )
    finally:
        session.pool.shutdown()
