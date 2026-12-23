"""Known curvatures, physical units, stationary point checks and native comparisons."""

import hashlib
import json
import math
import os
import shutil
from dataclasses import replace
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import (
    Atom,
    DFTBPlus,
    Molecule,
    Psi4,
    PySCF,
    QuantumStudy,
    Substance,
    TBLite,
    g_per_mol,
    inverse_cm,
    kJ_per_mol,
    m,
    nm,
)
from kidepolku.quantum import BOHR_NM, ElectronicOutput
from kidepolku.studio._server import Session
from kidepolku.vibrations import _basis, _modes


def water(basis: str = "STO-3G") -> QuantumStudy:
    return Substance("water").quantum(method="RHF", basis=basis, charge=0, multiplicity=1)


def spring_study(mass: float = 1.0) -> QuantumStudy:
    return Molecule(
        [
            Atom("H", (x * BOHR_NM * nm, 0 * nm, 0 * nm), mass=mass * g_per_mol)
            for x in (0, 2)
        ]
    ).quantum(method="RHF", basis="STO-3G", charge=0, multiplicity=1)


def spring(study: QuantumStudy, out: Path, k: float = 0.25) -> ElectronicOutput:
    # V = k (r - 2)^2 / 2 in atomic units.
    a, b = (p for _, p in study.centers)
    r = math.dist(a, b)
    x, y, z = (k * (r - 2) * (u - v) / r for u, v in zip(a, b, strict=True))
    return ElectronicOutput("test", 0.5 * k * (r - 2) ** 2, ((x, y, z), (-x, -y, -z)))


@pytest.mark.parametrize("mass", [1.0, 2.0])
def test_known_diatomic_masses_and_units(tmp_path: Path, mass: float) -> None:
    pytest.importorskip("scipy")
    with (
        patch.object(PySCF, "require"),
        patch.object(PySCF, "evaluate", side_effect=spring),
    ):
        opt = spring_study(mass).optimize(backend=PySCF(tmp_path))
        result = opt.frequencies()
        with pytest.raises(FileExistsError):
            opt.frequencies()
    assert opt.iterations == 0
    assert result.linear and not result.imaginary_modes and not result.warnings
    with pytest.raises(ValueError, match="total dipole"):
        result.infrared_spectrum()
    assert len(result.wavenumbers) == 1
    assert result.masses == (mass * g_per_mol,) * 2
    # SI spring constant and reduced mass. Check cm^-1 to m^-1 separately.
    stiffness = 0.25 * 4.359744722206e-18 / (5.29177210544e-11**2)
    reduced = mass * 1e-3 / 6.02214076e23 / 2
    expected = math.sqrt(stiffness / reduced) / (2 * math.pi * 299792458)
    assert result.wavenumbers[0].to(m**-1).value == pytest.approx(expected, rel=1e-9)
    assert result.wavenumbers[0].to(inverse_cm).value == pytest.approx(expected / 100)
    meta = json.loads((result.directory / "provenance.json").read_bytes())
    assert meta["mass_sources"] == ["explicit", "explicit"]
    assert meta["rigid_modes"] == 5
    assert len(meta["component_provenance_sha256"]) == 12
    assert (
        meta["optimization_provenance_sha256"]
        == hashlib.sha256((tmp_path / "provenance.json").read_bytes()).hexdigest()
    )
    for name, digest in meta["component_provenance_sha256"].items():
        assert (
            hashlib.sha256(
                (result.directory / name / "provenance.json").read_bytes()
            ).hexdigest()
            == digest
        )
    for name in ("frequencies.csv", "hessian.json"):
        assert (
            hashlib.sha256((result.directory / name).read_bytes()).hexdigest()
            == meta["sha256"][name]
        )


def test_negative_curvature_is_imaginary(tmp_path: Path) -> None:
    pytest.importorskip("scipy")
    with (
        patch.object(PySCF, "require"),
        patch.object(PySCF, "evaluate", side_effect=lambda s, p: spring(s, p, -0.25)),
    ):
        result = spring_study().optimize(backend=PySCF(tmp_path)).frequencies()
    assert result.imaginary_modes == (1,)
    with pytest.raises(ValueError, match="imaginary"):
        result.infrared_spectrum()
    assert result.wavenumbers[0].value < 0
    assert "Imaginary" in result.warnings[0]
    assert (result.directory / "frequencies.csv").read_text().strip().endswith(",True")


def test_projection_and_invalid_hessians() -> None:
    np = pytest.importorskip("numpy")
    linear = np.array([[0.0, 0.0, 1.0], [0.0, 0.0, 0.0], [0.0, 0.0, -1.0]])
    mass = np.array([16.0, 12.0, 16.0])
    flag, basis = _basis(np, linear, mass)
    assert flag and basis.shape == (9, 4)
    bent = linear.copy()
    bent[0, 0] = 1e-6
    with pytest.raises(ValueError, match="Near-linear"):
        _basis(np, bent, mass)
    bent[0, 0] = 1
    flag, basis = _basis(np, bent, mass)
    assert not flag and basis.shape == (9, 3)
    spring_matrix = np.kron(np.eye(3) - np.ones((3, 3)) / 3, np.eye(3))
    values = _modes(np, spring_matrix, mass, basis)[0]
    rotation = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    _, moved = _basis(np, bent @ rotation + np.array([10, -2, 7]), mass)
    assert _modes(np, spring_matrix, mass, moved)[0] == pytest.approx(values)
    for invalid in [np.eye(9), np.full((9, 9), np.nan), np.triu(spring_matrix)]:
        with pytest.raises(ValueError, match="Hessian"):
            _modes(np, invalid, mass, basis)


def test_wrong_profile_and_steps_fail_before_run(tmp_path: Path) -> None:
    with patch.object(QuantumStudy, "run") as process:
        with pytest.raises(ValueError, match="RHF"):
            replace(water(), method="PBE0").optimize(backend=PySCF(tmp_path))
        with pytest.raises(ValueError, match="RHF"):
            water().optimize(backend=TBLite(tmp_path))
        with pytest.raises(ValueError, match="neutral"):
            replace(water(), charge=2).optimize(backend=Psi4(directory=tmp_path))
        for steps in (True, 0, -1):
            with pytest.raises(ValueError, match="max_steps"):
                water().optimize(backend=PySCF(tmp_path), max_steps=steps)
        process.assert_not_called()
    assert not list(tmp_path.iterdir())


def test_unconverged_or_changed_endpoint(tmp_path: Path) -> None:
    pytest.importorskip("scipy")
    with (
        patch.object(PySCF, "require"),
        patch.object(PySCF, "evaluate", side_effect=spring),
    ):
        opt = spring_study().optimize(backend=PySCF(tmp_path))
    with patch.object(QuantumStudy, "run") as process:
        with pytest.raises(ValueError, match="endpoint"):
            replace(opt, final_study=replace(opt.final_study, source="other")).frequencies()
        with pytest.raises(ValueError, match="Native xTB"):
            replace(opt, _backend=None).frequencies()
        with pytest.raises(ValueError, match="endpoint"):
            replace(
                opt, final_study=replace(opt.final_study, molecule=spring_study(2).molecule)
            ).frequencies()
        (opt.final.directory / "provenance.json").write_text("{}")
        with pytest.raises(ValueError, match="endpoint"):
            opt.frequencies()
        (opt.directory / "provenance.json").write_text("{}")
        with pytest.raises(ValueError, match="endpoint"):
            opt.frequencies()
        process.assert_not_called()


def test_fresh_gradient_really_checked(tmp_path: Path) -> None:
    pytest.importorskip("scipy")
    good = spring(spring_study(), tmp_path)
    bad = replace(good, gradient=((0.01, 0, 0), (-0.01, 0, 0)))
    with (
        patch.object(PySCF, "require"),
        patch.object(PySCF, "evaluate", side_effect=[good, bad]),
        pytest.raises(ValueError, match="Repeated endpoint"),
    ):
        spring_study().optimize(backend=PySCF(tmp_path))
    assert not (tmp_path / "optimized.xyz").exists()


@pytest.mark.parametrize("basis", ["STO-3G", "6-31G"])
def test_water_against_analytic_pyscf(tmp_path: Path, basis: str) -> None:
    pytest.importorskip("pyscf")
    np = pytest.importorskip("numpy")
    gto = import_module("pyscf.gto")
    scf = import_module("pyscf.scf")
    thermo = import_module("pyscf.hessian.thermo")
    elements = import_module("pyscf.data.elements")
    study = water(basis)
    initial = study.fingerprint
    opt = study.optimize(backend=PySCF(tmp_path))
    assert study.fingerprint == initial
    assert opt.energy_change.to(kJ_per_mol).value < 0
    assert opt.final_study.fingerprint != initial
    assert "RHF" in opt.quantum(method="RHF", basis="6-31G").source
    result = opt.frequencies()
    assert not result.linear and not result.warnings and not result.imaginary_modes
    mol = gto.M(atom=list(opt.final_study.centers), basis=basis, unit="Bohr", verbose=0)
    solver = scf.RHF(mol).run(conv_tol=1e-12)
    assert solver.converged
    reference = thermo.harmonic_analysis(
        mol,
        solver.Hessian().kernel(),
        mass=np.array([elements.COMMON_ISOTOPE_MASSES[i] for i in [8, 1, 1]]),
    )
    assert len(result.wavenumbers) == 3
    assert [v.value for v in result.wavenumbers] == pytest.approx(
        reference["freq_wavenumber"], abs=0.03
    )
    if basis == "STO-3G":
        assert opt.energy.value == pytest.approx(-196822.946554, abs=0.0001)
        assert [v.value for v in result.wavenumbers] == pytest.approx(
            [2170.046, 4140.006, 4391.069], abs=0.03
        )


def test_incomplete_optimization_has_no_final_result(tmp_path: Path) -> None:
    pytest.importorskip("pyscf")
    with pytest.raises(RuntimeError, match="did not converge"):
        water().optimize(backend=PySCF(tmp_path), max_steps=1)
    assert (tmp_path / "initial" / "provenance.json").exists()
    assert not (tmp_path / "provenance.json").exists()


@pytest.mark.parametrize(
    "engine,method,basis",
    [("XTB", "GFN2-xTB", None), ("PySCF", "PBE0", "STO-3G"), ("MOPAC", "PM7", None)],
)
def test_studio_refuses_unsupported_modes(
    tmp_path: Path, engine: str, method: str, basis: str | None
) -> None:
    pytest.importorskip("rdkit")
    session = Session(tmp_path / "runs", None, True)
    try:
        g = session.dispatch("view", dict(key="962", seed=42))
        settings = dict(
            engine=engine, method=method, basis=basis, kind="frequencies", seed=42
        )
        with pytest.raises(ValueError, match="Choose RHF"):
            session.dispatch(
                "review", dict(key="962", cid=962, geometry=g["sha256"], settings=settings)
            )
        assert not session.pending
    finally:
        session.pool.shutdown()


def test_studio_water_to_modes(tmp_path: Path) -> None:
    pytest.importorskip("rdkit")
    pytest.importorskip("tblite.interface")
    pytest.importorskip("scipy")
    session = Session(tmp_path / "runs", None, True)
    try:
        g = session.dispatch("view", dict(key="962", seed=42))
        settings = dict(
            engine="TBLite", method="GFN2-xTB", basis=None, kind="frequencies", seed=42
        )
        preview = session.dispatch(
            "review", dict(key="962", cid=962, geometry=g["sha256"], settings=settings)
        )
        assert "result.frequencies()" in preview["code"]
        reply = session.dispatch("run", dict(ticket=preview["ticket"], cid=962))
        data = session.runs[reply["id"]].result(timeout=60)
        assert data["results"]["wavenumbers"] == pytest.approx(
            [1539.66, 3643.17, 3651.34], abs=0.1
        )
        assert data["results"]["imaginary"] == ()
        assert len(data["csv"].splitlines()) == 4
        metadata = data["provenance"]["frequencies"]
        assert len(metadata["component_provenance_sha256"]) == 18
        assert metadata["parameters"]["pubchem"]["cid"] == 962
    finally:
        session.pool.shutdown()


@pytest.mark.skipif(not shutil.which("psi4"), reason="Optional Psi4")
def test_native_psi4_harmonic_water(tmp_path: Path) -> None:
    pytest.importorskip("scipy")
    opt = water().optimize(backend=Psi4(directory=tmp_path))
    result = opt.frequencies()
    assert [v.value for v in result.infrared_spectrum().intensities] == pytest.approx(
        [7.23762263, 44.28717912, 29.97220895], abs=0.005
    )
    assert opt.energy.value == pytest.approx(-196822.946554, abs=0.0001)
    assert [v.value for v in result.wavenumbers] == pytest.approx(
        [2170.046, 4140.006, 4391.069], abs=0.03
    )


@pytest.mark.skipif(
    not shutil.which("dftb+") or not os.getenv("KIDEPOLKU_DFTB_SK"),
    reason="Optional DFTB+ with mio-1-1",
)
def test_native_dftb_harmonic_water(tmp_path: Path) -> None:
    pytest.importorskip("scipy")
    job = Substance("water").quantum(method="SCC-DFTB", charge=0, multiplicity=1)
    opt = job.optimize(backend=DFTBPlus(directory=tmp_path))
    result = opt.frequencies()
    assert opt.energy_change.value < 0
    assert [v.value for v in result.wavenumbers] == pytest.approx(
        [1525.096, 3712.386, 3983.795], abs=0.1
    )
    assets = opt.final_study.parameters["skf_sha256"]
    assert isinstance(assets, dict) and len(assets) == 4
    assert [v.value for v in result.infrared_spectrum().intensities] == pytest.approx(
        [73.46, 33.78, 21.44], abs=0.03
    )
