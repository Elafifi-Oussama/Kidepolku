"""Local names, scientific refusals and native energy and force regressions."""

import hashlib
import json
import shutil
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import GROMACS, LAMMPS, Box, K, OpenMM, Substance, fs, kJ_per_mol, nm
from kidepolku.bio import BioError, Ligand


@pytest.mark.parametrize(
    "name",
    [
        "butanol",
        "2-butanol",
        "(R)-butan-2-ol",
        "(s)-butan-2-ol",
        "ethanoI",
        "",
        "C4H10O",
        "../ethanol",
        "إيثانول",
    ],
)
def test_name_not_guessed(name: str) -> None:
    with pytest.raises(ValueError):
        Substance(name)


def test_refuse_unsupported_request(tmp_path: Path) -> None:
    assert Substance(" Ethanol ").name == "ethanol"
    assert Substance("(S)-2-butanol").name == "(S)-butan-2-ol"
    with pytest.raises(ValueError, match="argon"):
        Substance("ethanol").dynamics(
            grid=(2, 2, 2),
            box=Box.cubic(2 * nm),
            initial_temperature=85 * K,
            timestep=1 * fs,
            seed=5,
        )
    with pytest.raises(ValueError, match="grid"):
        Substance("argon").dynamics(
            grid=(True, 2, 2),
            box=Box.cubic(2 * nm),
            initial_temperature=85 * K,
            timestep=1 * fs,
            seed=5,
        )
    with pytest.raises(ValueError, match="seed"):
        Substance("ethanol").single_point(seed=0)
    with pytest.raises(ValueError, match="ethanol"):
        Substance("argon").single_point(seed=2)
    point = Substance("ethanol").single_point(seed=42)
    with pytest.raises(FileNotFoundError, match="GROMACS"):
        point.run(backend=GROMACS("not-installed-kidepolku", directory=tmp_path))
    with pytest.raises(ValueError, match="Dynamics options"):
        point.run(backend=LAMMPS(directory=tmp_path, thermo_every=1))
    with (
        patch("kidepolku.substance.files") as resources,
        pytest.raises(ValueError, match="Changed"),
    ):
        resources.return_value.joinpath.return_value.read_bytes.return_value = b"changed"
        point.run(backend=OpenMM(tmp_path))
    assert not list(tmp_path.iterdir())


def test_stereo_lookup_preserves_exact_descriptor(tmp_path: Path) -> None:
    with patch("kidepolku.bio._cache._download") as fetch:
        for label in ("R", "S"):
            with pytest.raises(
                BioError, match=f"Offline cache miss.*%28{label}%29-butan-2-ol"
            ):
                Ligand.from_pubchem(
                    f"({label})-butan-2-ol", cache_dir=tmp_path, offline=True
                )
        for text in ("(s)-butan-2-ol", "(S)-../a", "(R)-a/b", "(S)-"):
            with pytest.raises(BioError, match="simple compound"):
                Ligand.from_pubchem(text, cache_dir=tmp_path)
        fetch.assert_not_called()


@pytest.mark.parametrize(
    "name,count,energy",
    [("ethanol", 9, 47.9009617325), ("(S)-butan-2-ol", 15, 71.5430990892)],
)
def test_named_single_point(tmp_path: Path, name: str, count: int, energy: float) -> None:
    pytest.importorskip("openff.interchange")
    np = pytest.importorskip("numpy")
    mm = pytest.importorskip("openmm")
    study = Substance(name).single_point(seed=42)
    result = study.run(backend=OpenMM(tmp_path))
    assert result.directory == tmp_path
    assert result.energy.to(kJ_per_mol).value == pytest.approx(energy, abs=1e-6)
    assert result.atom_maps == tuple(range(1, count + 1))
    info = json.loads((tmp_path / "provenance.json").read_bytes())
    assert info["parameters"] == study.parameters
    assert info["sha256"]["source.sdf"] == study.parameters["sdf_sha256"]
    assert info["graph"]["formula"] == ("C2H6O" if count == 9 else "C4H10O")
    for folder, digest in info["component_provenance_sha256"].items():
        assert (
            hashlib.sha256((tmp_path / folder / "provenance.json").read_bytes()).hexdigest()
            == digest
        )
    system = mm.XmlSerializer.deserialize((tmp_path / "engine/system.xml").read_text())
    state = mm.XmlSerializer.deserialize((tmp_path / "engine/state.xml").read_text())
    context = mm.Context(
        system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference")
    )
    coords = state.getPositions(asNumpy=True).value_in_unit(mm.unit.nanometer)

    def potential(point: object) -> float:
        context.setPositions(point)
        return float(
            context.getState(getEnergy=True)
            .getPotentialEnergy()
            .value_in_unit(mm.unit.kilojoule_per_mole)
        )

    for i, axis in np.ndindex(coords.shape):
        h = np.zeros_like(coords)
        h[i, axis] = 1e-6
        expected = (potential(coords - h) - potential(coords + h)) / 2e-6
        assert result.forces[i][axis].to(kJ_per_mol / nm).value == pytest.approx(
            expected, abs=3e-6
        )
    with pytest.raises(FileExistsError):
        study.run(backend=OpenMM(tmp_path))


@pytest.mark.parametrize("name", ["ethanol", "(S)-butan-2-ol"])
@pytest.mark.parametrize("engine", ["GROMACS", "LAMMPS"])
def test_native_molecular_point(tmp_path: Path, engine: str, name: str) -> None:
    pytest.importorskip("openff.interchange")
    if engine == "GROMACS":
        pytest.importorskip("MDAnalysis")
    if not shutil.which("gmx" if engine == "GROMACS" else "lmp"):
        pytest.skip("Optional native engine")
    plan = Substance(name).single_point(seed=42)
    ref = plan.run(backend=OpenMM(tmp_path / "ref"))
    folder = tmp_path / engine
    backend = GROMACS(directory=folder) if engine == "GROMACS" else LAMMPS(directory=folder)
    point = plan.run(backend=backend)
    assert point.atom_maps == ref.atom_maps
    meta = json.loads((folder / "provenance.json").read_bytes())
    base = json.loads((ref.directory / "provenance.json").read_bytes())
    assert meta["engine"] == engine
    for digest in ("conformer_sha256", "charges_sha256", "ledger_sha256"):
        assert meta[digest] == base[digest]
    assert (
        folder / "engine" / ("run.trr" if engine == "GROMACS" else "trajectory.dump")
    ).is_file()
    etol, ftol = (1e-4, 0.03) if engine == "GROMACS" else (1e-6, 1e-5)
    assert abs((point.energy - ref.energy).to(kJ_per_mol).value) < etol
    for actual, expected in zip(point.forces, ref.forces, strict=True):
        assert (
            max(
                abs((x - y).to(kJ_per_mol / nm).value)
                for x, y in zip(actual, expected, strict=True)
            )
            < ftol
        )


@pytest.mark.parametrize("engine", ["OpenMM", "LAMMPS", "GROMACS"])
def test_named_argon_series(tmp_path: Path, engine: str) -> None:
    if engine == "OpenMM":
        pytest.importorskip("openmm")
        backend: OpenMM | GROMACS | LAMMPS = OpenMM(directory=tmp_path)
    elif engine == "LAMMPS":
        if not shutil.which("lmp"):
            pytest.skip("Optional LAMMPS")
        backend = LAMMPS(directory=tmp_path, thermo_every=1, dump_every=1, block_size=10)
    else:
        if not shutil.which("gmx"):
            pytest.skip("Optional GROMACS")
        backend = GROMACS(directory=tmp_path)
    sim = Substance("argon").dynamics(
        grid=(6, 6, 6),
        box=Box.cubic(2.2 * nm),
        initial_temperature=85 * K,
        timestep=1 * fs,
        seed=42,
    )
    run = sim.run(steps=100, backend=backend)
    assert len(run.thermo) == 101
    with pytest.warns(RuntimeWarning, match="Too short"):
        diagnostic = run.diagnose("temperature")
    assert diagnostic.interval == 1 * fs
    assert diagnostic.mean.unit == K
    assert diagnostic.uncertainty is None and 2 < diagnostic.effective_sample_size < 4
    with pytest.raises(ValueError, match="Too short"):
        run.diagnose("pressure", discard=2)
    with pytest.raises(ValueError, match="Choose temperature"):
        run.diagnose("unknown")
