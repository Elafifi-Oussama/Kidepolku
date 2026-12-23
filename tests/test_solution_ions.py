"""Small-cell electrolyte composition, NPT sampling and native engine checks."""

import csv
import json
import math
import shutil
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import (
    GROMACS,
    K,
    Ligand,
    OpenMM,
    Solution,
    bar,
    fs,
    g_per_cm3,
    mol_per_liter,
    nm,
    ps,
)
from kidepolku._solution_openmm import _ion_sites


def prepare(tmp_path: Path, charge: int, ion: str | None, pairs: int = 1) -> Solution:
    pytest.importorskip("rdkit")
    smiles, formula = {
        0: ("CO", "CH4O"),
        1: ("C[NH3+]", "CH6N+"),
        -1: ("CC(=O)[O-]", "C2H3O2-"),
    }[charge]
    entry = dict(CID=100, SMILES=smiles, MolecularFormula=formula, Charge=charge)
    raw = json.dumps({"PropertyTable": {"Properties": [entry]}}).encode()
    with patch("kidepolku.bio._cache._download", return_value=(raw, None)):
        compound = Ligand.from_pubchem(100, cache_dir=tmp_path)
    return compound.dissolve(
        confirm_cid=100,
        solvent="water",
        concentration=0.1 * mol_per_liter,
        density=1 * g_per_cm3,
        charges="Gasteiger",
        seed=42,
        nacl_pairs=pairs,
        counterion=ion,
    )


@pytest.mark.parametrize(
    "charge,ion,counts", [(1, "Cl-", (1, 2)), (-1, "Na+", (2, 1)), (0, None, (1, 1))]
)
def test_counterions(
    tmp_path: Path, charge: int, ion: str | None, counts: tuple[int, int]
) -> None:
    solution = prepare(tmp_path, charge, ion)
    assert (solution.sodium_count, solution.chloride_count) == counts
    assert (
        solution.sodium_count - solution.chloride_count + solution.origin.charge_number == 0
    )
    assert solution.parameters["initial_added_NaCl_mol_per_L"] == pytest.approx(0.1)
    if charge:
        with pytest.raises(ValueError, match="neutral"):
            replace(solution, charges="AM1-BCC")


@pytest.mark.parametrize(
    "charge,ion", [(1, None), (-1, None), (1, "Na+"), (-1, "Cl-"), (0, "Na+"), (0, "K+")]
)
def test_refuse_unbalanced(tmp_path: Path, charge: int, ion: str | None) -> None:
    with pytest.raises(ValueError, match="charge|counterion"):
        prepare(tmp_path, charge, ion)


@pytest.mark.parametrize("count", [-1, 6, True, 1.5])
def test_whole_pairs(tmp_path: Path, count: int) -> None:
    with pytest.raises(ValueError, match="nacl_pairs"):
        prepare(tmp_path, 0, None, count)


def test_periodic_exclusion() -> None:
    np = pytest.importorskip("numpy")
    # The first oxygen is close to the solute across the boundary.
    xyz = np.array(
        [
            [0.05, 0, 0],
            [1.99, 0, 0],
            [1.99, 0, 0],
            [1.99, 0, 0],
            [1, 1, 1],
            [1, 1, 1],
            [1, 1, 1],
        ],
        dtype=float,
    )
    assert _ion_sites(np, xyz, 1, 2, 1, 4) == [1]
    with pytest.raises(ValueError, match="separated"):
        _ion_sites(np, xyz, 1, 2, 2, 4)


def test_pressure_preflight(tmp_path: Path) -> None:
    spec = prepare(tmp_path, 0, None)
    out = tmp_path / "refused"
    for target, duration in [(0 * bar, 50 * fs), (1 * bar, 10 * fs), (1 * K, 50 * fs)]:
        with pytest.raises(ValueError, match="pressure|Pressure|NPT"):
            spec.simulate(
                temperature=300 * K, duration=duration, backend=OpenMM(out), pressure=target
            )
    assert not out.exists()


@pytest.mark.parametrize("engine", ["OpenMM", "GROMACS"])
def test_isotropic_electrolyte(tmp_path: Path, engine: str) -> None:
    for module in ("openmm", "openff.toolkit", "openff.interchange", "MDAnalysis"):
        pytest.importorskip(module)
    if engine == "GROMACS" and not shutil.which("gmx"):
        pytest.skip("Optional GROMACS")
    spec = prepare(tmp_path, -1, "Na+")
    out = tmp_path / "npt"
    backend = OpenMM(out) if engine == "OpenMM" else GROMACS(directory=out)
    run = spec.simulate(
        temperature=300 * K, duration=200 * fs, pressure=1 * bar, backend=backend
    )
    info = json.loads((out / "provenance.json").read_bytes())
    assert info["ensemble"] == "NPT" and info["target_pressure_bar"] == 1
    assert info["ions"] == ["Na", "Na", "Cl"]
    assert abs(info["net_charge_e"]) < 1e-10
    assert (run.sodium_count, run.chloride_count, run.water_count) == (2, 1, 547)
    assert run.atom_count == 1651
    assert run.minimization.constraints == 3 * 547
    assert run.times[-1] == 0.2 * ps and len(run.times) == 21
    assert any(v != run.volume[0] for v in run.volume)
    assert run.densities[0].value == pytest.approx(run.density.value, rel=2e-6)
    with (out / "cell.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    for t, p, v, density, c, row in zip(
        run.times,
        run.pressure,
        run.volume,
        run.densities,
        run.concentrations,
        rows,
        strict=True,
    ):
        assert float(row["time_ps"]) == t.to(ps).value
        assert math.isfinite(p.to(bar).value) and float(row["pressure_bar"]) == p.value
        assert math.isclose(v.to(nm**3).value * c.to(mol_per_liter).value * 0.602214076, 1)
        assert math.isclose(
            density.to(g_per_cm3).value * 1000 / c.value, info["mass_g_per_mol"]
        )
    with pytest.raises(ValueError, match="Too short"):
        run.diagnose("pressure")
    analysis = run.water_structure(
        edges=[0 * nm, 0.2 * nm, 0.35 * nm, 0.5 * nm],
        max_distance=0.35 * nm,
        min_angle_degrees=150,
    )
    assert len(analysis.hydrogen_bonds) == len(run.times)
    assert all(x > 0 for x in analysis.hydrogen_bonds)
    assert analysis.rdf.counts[0] == 0
    assert analysis.rdf.counts[1] > run.water_count
    assert analysis.rdf.coordination[-1] == pytest.approx(
        2 * sum(analysis.rdf.counts) / (run.water_count * len(run.times))
    )
    assert analysis.rdf.ideal[-1] == pytest.approx(
        math.comb(run.water_count, 2)
        * 4
        * math.pi
        / 3
        * (0.5**3 - 0.35**3)
        * sum(1 / v.value for v in run.volume),
        rel=3e-6,
    )
    if engine == "OpenMM":
        trace = run.read_trajectory()
        assert [x.element for x in trace.atoms[-3:]] == ["Na", "Na", "Cl"]
        for frame, vol in zip(trace.frames, run.volume, strict=True):
            assert frame.box and frame.box.volume.value == pytest.approx(
                vol.value, rel=2e-6
            )
        with pytest.raises(ValueError, match="fixed"):
            trace.unwrap()
    else:
        assert info["pressure_controls"]["pcoupl"] == "C-rescale"
        assert (out / "cell.xvg").is_file()
        assert info["endpoint_checks"][-1]["force_rms_kJ_mol_nm"] < 0.05

    with run.trajectory.open("ab") as stream:
        stream.write(b"changed")
    with pytest.raises(ValueError, match="Changed solution file"):
        run.water_structure(
            edges=[0 * nm, 0.5 * nm], max_distance=0.35 * nm, min_angle_degrees=150
        )


def test_water_geometry_known_across_boundary() -> None:
    from kidepolku._solution_water import _frame

    np = pytest.importorskip("numpy")
    # Two oxygens are 0.25 nm apart through the face. One O-H points at the other O.
    waters = np.array(
        [
            [[0.125, 0, 0], [0.025, 0, 0], [0.125, 0.1, 0]],
            [[1.875, 0, 0], [1.875, 0.1, 0], [1.875, 0, 0.1]],
        ]
    )
    assert _frame(np, waters, 2, (0, 0.25, 0.5), 0.35, 150) == ([0, 1], 1)
    assert _frame(np, waters, 2, (0, 0.25), 0.25, 150) == ([0], 0)
    with pytest.raises(ValueError, match="half"):
        _frame(np, waters, 2, (0, 1.1), 0.35, 150)
