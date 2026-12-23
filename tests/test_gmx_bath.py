"""One Ar profile with native GROMACS processed control checks."""

import hashlib
import json
import shutil
from dataclasses import replace
from pathlib import Path

import pytest

from kidepolku import (
    GROMACS,
    NPT,
    NVT,
    Atom,
    Barostat,
    Box,
    IsotropicCRescale,
    K,
    LennardJones,
    Pa,
    Quantity,
    Simulation,
    System,
    Thermostat,
    bar,
    e,
    fs,
    g_per_mol,
    nm,
    ps,
)
from kidepolku.gromacs import _processed


def argon_bath() -> Simulation:
    atom = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
    return Simulation(
        System.from_atoms([atom] * 216, Box.cubic(2.2 * nm)).on_grid((6, 6, 6)),
        NVT(85 * K, Thermostat(100 * fs)),
        1 * fs,
        42,
        LennardJones.for_substance("argon"),
    )


def test_real_bath(tmp_path: Path) -> None:
    if not shutil.which("gmx"):
        pytest.skip("Requires GROMACS")
    folder = GROMACS(directory=tmp_path).prepare_v_rescale(argon_bath(), 20, group="System")
    info = json.loads((folder / "provenance.json").read_text())
    assert info["degrees_of_freedom"] == 645
    assert info["inputs"]["ensemble"]["name"] == "NVT"
    assert not (folder / "run.trr").exists()
    assert (
        info["sha256"]["run.tpr"]
        == hashlib.sha256((folder / "run.tpr").read_bytes()).hexdigest()
    )
    _processed(
        folder,
        {
            "tcoupl": "v-rescale",
            "tau-t": "0.1",
            "ref-t": "85",
            "tc-grps": "System",
            "pcoupl": "no",
            "ld-seed": "42",
        },
        645,
    )


def test_wrong_profile(tmp_path: Path) -> None:
    sim = argon_bath()
    for ensemble, group in (
        (NVT(85 * K), "System"),
        (NVT(85 * K, Thermostat(1 * ps)), "Ar"),
        (NVT(85 * K, Thermostat(1 * nm)), "System"),
    ):
        with pytest.raises(ValueError):
            GROMACS(directory=tmp_path).prepare_v_rescale(
                replace(sim, ensemble=ensemble), 20, group=group
            )
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize(
    "line",
    [
        "tcoupl = berendsen",
        "tcoupl = no",
        "tcoupl = v-rescale\ntcoupl = no",
        "tcoupl = v-rescale",
    ],
)
def test_substitution(tmp_path: Path, line: str) -> None:
    (tmp_path / "mdout.mdp").write_text(line)
    (tmp_path / "grompp.txt").write_text(
        "Number of degrees of freedom in T-Coupling group System is 648.00"
    )
    with pytest.raises(ValueError, match="tcoupl|degrees"):
        _processed(tmp_path, {"tcoupl": "v-rescale"}, 645)


def test_real_integration(tmp_path: Path) -> None:
    import csv
    import subprocess

    if not shutil.which("gmx"):
        pytest.skip("Requires GROMACS")
    with pytest.warns(RuntimeWarning, match="Too few"):
        run = GROMACS(directory=tmp_path / "generated").run_v_rescale(
            argon_bath(), 20, group="System"
        )
    info = json.loads((run.directory / "provenance.json").read_text())
    assert (
        info["mode"] == "local-execution" and info["verified_mdp"]["tcoupl"] == "v-rescale"
    )
    assert {"run.trr", "thermo.csv", "run.edr", "mdout.mdp"} <= info["sha256"].keys()
    assert run.temperature.uncertainty is None
    fixtures = Path(__file__).parent / "fixtures" / "gromacs"
    for cmd in [
        [
            "grompp",
            "-f",
            str(fixtures / "bath.mdp"),
            "-p",
            str(fixtures / "argon.top"),
            "-c",
            str(run.directory / "system.gro"),
            "-o",
            "ref.tpr",
        ],
        ["mdrun", "-deffnm", "ref", "-nt", "1", "-nb", "cpu"],
        ["energy", "-f", "ref.edr", "-o", "ref.xvg", "-dp", "-xvg", "none"],
    ]:
        subprocess.run(
            ["gmx", *cmd],
            cwd=tmp_path,
            text=True,
            check=True,
            input="Potential\nKinetic-En.\nTotal-Energy\nTemperature\nPressure\n0\n",
            capture_output=True,
        )
    ref = (tmp_path / "ref.xvg").read_text().splitlines()
    with (run.directory / "thermo.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == len(ref) == 21
    errors = []
    for i, (line, sample) in enumerate(zip(ref, rows, strict=True)):
        time, u, k, total, t, p = map(float, line.split())
        assert time == pytest.approx(0.001 * i) and int(sample["step"]) == i
        values = [
            float(sample[key])
            for key in ("potential_kJ_mol", "kinetic_kJ_mol", "total_kJ_mol", "K", "Pa")
        ]
        values[-1] /= 100000
        for x, y in zip(values, [u, k, total, t, p], strict=True):
            errors.append(abs(x - y))
            assert abs(x - y) < 1e-4
    print(max(errors), rows[0], rows[-1])
    assert float(rows[0]["K"]) == pytest.approx(85, abs=0.001)
    assert abs(float(rows[-1]["total_kJ_mol"]) - float(rows[0]["total_kJ_mol"])) > 0.1


def test_missing_step(tmp_path: Path) -> None:
    from kidepolku.gromacs import _read_xvg

    if not shutil.which("gmx"):
        pytest.skip("Requires GROMACS")
    with pytest.warns(RuntimeWarning):
        GROMACS(directory=tmp_path).run_v_rescale(argon_bath(), 4, group="System")
    path = tmp_path / "energy.xvg"
    path.write_text("\n".join(path.read_text().splitlines()[:-1]))
    with pytest.raises(ValueError, match="samples"):
        _read_xvg(path, 4, 0.001, 216)


def argon_cell() -> Simulation:
    return replace(
        argon_bath(),
        ensemble=NPT(85 * K, 100000 * Pa, Thermostat(100 * fs), Barostat(2000 * fs)),
    )


def test_isotropic_deck(tmp_path: Path) -> None:
    if not shutil.which("gmx"):
        pytest.skip("Requires GROMACS")
    pressure = IsotropicCRescale(1e-9 / Pa, every=5)
    GROMACS(directory=tmp_path).prepare_v_rescale(
        argon_cell(), 20, group="System", pressure=pressure
    )
    _processed(
        tmp_path,
        {
            "pcoupl": "C-rescale",
            "pcoupltype": "isotropic",
            "nstpcouple": "5",
            "compressibility": "0.0001",
            "ref-p": "1",
            "tau-p": "2",
        },
        645,
    )
    assert not (tmp_path / "run.trr").exists()
    data = json.loads((tmp_path / "provenance.json").read_text())
    assert data["inputs"]["ensemble"]["name"] == "NPT"
    assert data["verified_mdp"]["pcoupl"] == "C-rescale"
    with pytest.raises(ValueError, match="pcoupl"):
        _processed(tmp_path, {"pcoupl": "Parrinello-Rahman"}, 645)


@pytest.mark.parametrize(
    ("k", "every"),
    [(1 * bar, 1), (0 / bar, 1), (-1 / bar, 1), (1 / bar, 0), (1 / bar, True)],
)
def test_bad_pressure_control(k: Quantity, every: int) -> None:
    with pytest.raises(ValueError):
        IsotropicCRescale(k, every)


def test_wrong_cell(tmp_path: Path) -> None:
    engine = GROMACS(directory=tmp_path)
    control = IsotropicCRescale(0.0001 / bar, 5)
    with pytest.raises(ValueError, match="NPT"):
        engine.prepare_v_rescale(argon_bath(), 20, group="System", pressure=control)
    with pytest.raises(ValueError, match="Isotropic"):
        engine.prepare_v_rescale(argon_cell(), 20, group="System")
    for p, t in [(1 * K, 1 * ps), (1 * bar, 2 * nm), (1 * bar, None), (-1 * bar, 1 * ps)]:
        sim = replace(
            argon_bath(), ensemble=NPT(85 * K, p, Thermostat(100 * fs), Barostat(t))
        )
        with pytest.raises(ValueError):
            engine.prepare_v_rescale(sim, 20, group="System", pressure=control)
    assert not list(tmp_path.iterdir())


def test_npt_smoke(tmp_path: Path) -> None:
    from kidepolku import NVE
    from kidepolku._portable import initial_state
    from kidepolku.gromacs import _read_cells
    from kidepolku.units import kg, m

    if not shutil.which("gmx"):
        pytest.skip("Requires GROMACS")
    trr = pytest.importorskip("MDAnalysis.coordinates.TRR")
    with pytest.warns(RuntimeWarning, match="Too few"):
        run = GROMACS(directory=tmp_path).run_v_rescale(
            argon_cell(), 20, group="System", pressure=IsotropicCRescale(0.0001 / bar, 5)
        )
    assert len(run.cells) == 21
    info = json.loads((tmp_path / "provenance.json").read_text())
    assert (
        info["sha256"]["cell.xvg"]
        == hashlib.sha256((tmp_path / "cell.xvg").read_bytes()).hexdigest()
    )
    assert len({c.volume.value for c in run.cells}) > 1
    errors = []
    with trr.TRRReader(str(run.trajectory), convert_units=False) as reader:
        for frame, c in zip(reader, run.cells, strict=True):
            assert c.time.to(ps).value == pytest.approx(frame.time, abs=1e-7)
            assert c.volume.to(nm**3).value == pytest.approx(frame.volume, rel=2e-6)
            assert max(frame.dimensions[:3]) - min(frame.dimensions[:3]) < 1e-6
            expected = 216 * 39.948 * 1.66053906660 / float(frame.volume)
            errors.append(abs(c.density.to(kg / m**3).value - expected))
    assert max(errors) < 0.001
    print(max(errors), run.cells[0], run.cells[-1])
    path = tmp_path / "cell.xvg"
    original = path.read_text()
    state = initial_state(
        replace(
            argon_cell(), ensemble=NVE(initial_temperature=85 * K, shared_velocities=True)
        ),
        20,
    )
    for old, new in (
        ("kg/m^3", "kg/L"),
        ("0.001000", "0.002000"),
        (original.split()[-1], "0"),
    ):
        path.write_text(original.replace(old, new))
        with pytest.raises(ValueError):
            _read_cells(path, state)
