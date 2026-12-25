"""The shared fluid route: exact two-atom results, file formats and engine agreement."""

import math
import os
import random
import re
import shutil
import struct
from dataclasses import replace
from importlib.util import find_spec
from pathlib import Path
from threading import Event, Timer
from unittest.mock import patch

import pytest

from kidepolku import _fluid
from kidepolku._fluid import ENGINES, Fluid, Series, Stopped, gromacs_files, lammps_files
from kidepolku._portable import R
from kidepolku.fluids import MODELS
from kidepolku.study import _grid
from kidepolku.units import kJ_per_mol, nm

INSTALLED = {
    "LAMMPS": shutil.which("lmp"),
    "OpenMM": find_spec("openmm"),
    "GROMACS": shutil.which("gmx"),
}
each_engine = pytest.mark.parametrize(
    "engine",
    [
        pytest.param(n, marks=pytest.mark.skipif(not ok, reason=f"{n} is not installed"))
        for n, ok in INSTALLED.items()
    ],
)
needs_all = pytest.mark.skipif(not all(INSTALLED.values()), reason="Needs three engines")


def argon(count: int = 216, side: float = 2.1976306685638374) -> Fluid:
    lj = MODELS[0].potential()
    return Fluid(
        symbol="Ar",
        mass=39.948,
        epsilon=lj.epsilon.to(kJ_per_mol).value,
        sigma=lj.sigma.to(nm).value,
        cutoff=lj.cutoff.to(nm).value,
        positions=_grid(count, side),
        side=side,
        ensemble="NVE",
        temperature=85.0,
        pressure=None,
        timestep=0.002,
        steps=100,
        seed=42,
        frame_stride=50,
    )


def pair_terms(f: Fluid, r: float) -> tuple[float, float]:
    """Return the exact shifted energy and r.F of one pair."""
    if r >= f.cutoff:
        return 0.0, 0.0
    q, c = (f.sigma / r) ** 6, (f.sigma / f.cutoff) ** 6
    return 4 * f.epsilon * (q * (q - 1) - c * (c - 1)), 24 * f.epsilon * q * (2 * q - 1)


@each_engine
@pytest.mark.parametrize("ratio", [0.95, 1.12246, 1.5, 2.49, 2.51])
def test_one_pair_is_exact(engine: str, ratio: float, tmp_path: Path) -> None:
    """Energy, virial pressure and temperature of two atoms follow from algebra."""
    base = argon()
    r = ratio * base.sigma
    # The pair crosses the periodic boundary, so the minimum image is tested too.
    f = replace(
        base,
        positions=((0.02, 1.0, 1.0), (0.02 - r + base.side, 1.0, 1.0)),
        steps=10,
        frame_stride=10,
    )
    s = ENGINES[engine](f, tmp_path).series
    energy, virial = pair_terms(f, r)
    kinetic = 1.5 * R * f.temperature  # three modes after removing the centre of mass
    assert s.potential[0] == pytest.approx(energy, abs=2e-5)
    assert s.kinetic[0] == pytest.approx(kinetic, rel=1e-6)
    # LAMMPS rounds its Boltzmann constant 1.2 parts per million above the SI value.
    assert s.temperature[0] == pytest.approx(85, rel=2e-6)
    expected = (2 * kinetic + virial) / (3 * f.side**3) * 1.66053906717
    assert s.pressure[0] == pytest.approx(expected, abs=2e-4)


@needs_all
def test_engines_share_one_trajectory(tmp_path: Path) -> None:
    """Without a thermostat all engines follow the same path before chaos sets in."""
    runs = []
    for name, start in ENGINES.items():
        folder = tmp_path / name
        folder.mkdir()
        runs.append(start(replace(argon(), steps=500), folder).series)
    first = runs[0]
    for other in runs[1:]:
        assert other.temperature[-1] == pytest.approx(first.temperature[-1], abs=5e-3)
        assert other.potential[-1] == pytest.approx(first.potential[-1], abs=0.02)
        assert other.pressure[-1] == pytest.approx(first.pressure[-1], abs=0.02)


@needs_all
def test_new_route_matches_the_verified_control(tmp_path: Path) -> None:
    """The strided route reproduces the older every-step adapter exactly."""
    from kidepolku import OpenMM, Study

    study = Study(
        study="fluid",
        substance="argon",
        density="1.35 g/cm3",
        temperature="85 K",
        ensemble="NVE",
        time="0.4 ps",
        engine="OpenMM",
    )
    old = study.simulation().run(200, OpenMM(directory=tmp_path / "old"))
    (tmp_path / "new").mkdir()
    new = ENGINES["OpenMM"](study.request(), tmp_path / "new").series
    assert new.potential[-1] == pytest.approx(
        old.thermo[-1].potential_energy.value, abs=2e-3
    )
    assert new.temperature[-1] == pytest.approx(old.thermo[-1].temperature.value, abs=1e-3)


@each_engine
def test_a_gas_forgets_its_starting_grid(engine: str, tmp_path: Path) -> None:
    """Strong friction once kept OpenMM near its first grid, with an energy 9% too high.

    With almost free motion the mean energy after 20 ps must be near the Monte Carlo value
    of -0.280 kJ/mol. Friction of 10/ps gave -0.164 in this check.
    """
    from kidepolku import Study

    study = Study(
        study="fluid",
        substance="xenon",
        density="0.071 g/cm3",
        temperature="398.67 K",
        time="100 ps",
        equilibrate="20 ps",
    )
    means = []
    for seed in (1, 2, 3, 4):
        folder = tmp_path / str(seed)
        folder.mkdir()
        s = ENGINES[engine](replace(study.request(), seed=seed), folder).series
        means.append(math.fsum(s.potential[1000:]) / len(s.potential[1000:]) / 216)
    assert math.fsum(means) / 4 == pytest.approx(-0.280, abs=0.03)


@each_engine
def test_npt_moves_towards_the_target(engine: str, tmp_path: Path) -> None:
    f = replace(argon(), ensemble="NPT", pressure=10.0, steps=4000, frame_stride=1000)
    run = ENGINES[engine](f, tmp_path)
    assert min(run.series.volume) < f.side**3 < max(run.series.volume)
    assert 1.25 < f.density(run.series.volume[-1]) < 1.45
    text = (tmp_path / "trajectory.xyz").read_text()
    assert text.count("Lattice=") == 5
    sides = set(re.findall(r'Lattice="(\S+)', text))
    assert len(sides) == 5


@each_engine
def test_two_cores_change_nothing_physical(engine: str, tmp_path: Path) -> None:
    one, two = tmp_path / "1", tmp_path / "2"
    one.mkdir()
    two.mkdir()
    a = ENGINES[engine](argon(), one).series
    b = ENGINES[engine](replace(argon(), cores=2), two).series
    assert b.potential[-1] == pytest.approx(a.potential[-1], abs=5e-3)


@each_engine
def test_stop_ends_the_engine(engine: str, tmp_path: Path) -> None:
    stop = Event()
    Timer(1.0, stop.set).start()
    f = replace(argon(), steps=50_000_000, frame_stride=500_000)
    with pytest.raises(Stopped, match="Partial files"):
        ENGINES[engine](f, tmp_path, stop)


@each_engine
def test_an_exploding_run_is_an_ordinary_error(engine: str, tmp_path: Path) -> None:
    """OpenMM raises its own class here. It must not escape from a comparison."""
    base = argon()
    close = ((1.0, 1.0, 1.0), (1.0 + 0.02, 1.0, 1.0), (1.0, 1.0, 1.02))
    with pytest.raises((RuntimeError, ValueError)):
        ENGINES[engine](replace(base, positions=close, timestep=0.02), tmp_path)


@pytest.mark.parametrize("name", ["lmp", "gmx"])
def test_engine_errors_reach_the_researcher(name: str, tmp_path: Path) -> None:
    engine = {"lmp": "LAMMPS", "gmx": "GROMACS"}[name]
    variable = {"lmp": "KIDEPOLKU_LMP", "gmx": "KIDEPOLKU_GMX"}[name]
    with patch.dict(os.environ, {variable: "/no/such/program"}):
        with pytest.raises(FileNotFoundError, match="kidepolku doctor --test"):
            ENGINES[engine](argon(), tmp_path)
    if os.name == "nt":
        return
    fake = tmp_path / name
    fake.write_text("#!/bin/sh\necho 'ERROR: this build has no such style'\nexit 3\n")
    fake.chmod(0o755)
    folder = tmp_path / "run"
    folder.mkdir()
    with patch.dict(os.environ, {variable: str(fake)}):
        with pytest.raises(RuntimeError, match="code 3.*this build has no such style"):
            ENGINES[engine](argon(), folder)


@pytest.mark.skipif(
    not os.environ.get("KIDEPOLKU_TEST_GMX_MPI"), reason="External MPI build"
)
def test_external_mpi_gromacs(tmp_path: Path) -> None:
    with patch.dict(os.environ, KIDEPOLKU_GMX=os.environ["KIDEPOLKU_TEST_GMX_MPI"]):
        run = ENGINES["GROMACS"](argon(), tmp_path)
    assert run.series.potential[0] == pytest.approx(-1034.63, abs=0.5)


def test_decks_carry_converted_units() -> None:
    f = replace(argon(), ensemble="NPT", pressure=1.01325, cores=4)
    deck = lammps_files(f)["in.lammps"]
    assert "fix integrate all npt temp 85 85 100 iso 10 10 2000" in deck
    assert "pair_style lj/cut 8.5125" in deck
    energy = re.search(r"pair_coeff 1 1 (\S+) (\S+)", deck)
    assert (
        energy and float(energy[1]) == pytest.approx(0.996 / 4.184) and energy[2] == "3.405"
    )
    mdp = gromacs_files(f)["run.mdp"]
    assert (
        "ref-p = 10.1325\n" in mdp and "ref-t = 85\n" in mdp and "rvdw = 0.85125\n" in mdp
    )
    # A small cell has no room for a buffer and must rebuild the list at every step.
    tight = gromacs_files(argon(125, 1.8))["run.mdp"]
    assert "nstlist = 1\n" in tight and "rlist = 0.85125\n" in tight
    assert "nstlist = 10\n" in gromacs_files(argon())["run.mdp"]


def test_velocities_have_no_drift_and_the_exact_temperature() -> None:
    v = argon().velocities()
    for axis in range(3):
        assert math.fsum(x[axis] for x in v) == pytest.approx(0, abs=1e-12)
    kinetic = 0.5 * 39.948 * math.fsum(c * c for x in v for c in x)
    assert 2 * kinetic / (645 * R) == pytest.approx(85, rel=1e-13)


@pytest.mark.parametrize("count", [2, 7, 100, 216, 500, 1000])
def test_grid_spreads_any_count(count: int) -> None:
    points = _grid(count, 3.0)
    assert len(points) == len(set(points)) == count
    assert all(0 < c < 3 for p in points for c in p)


@pytest.mark.parametrize("wide", [False, True])
def test_trr_reader(wide: bool, tmp_path: Path) -> None:
    """Read a file written from the documented layout, with velocities to skip."""
    code, width = ("d", 8) if wide else ("f", 4)
    points = [(0.5, 1.25, 2.0), (1.5, 0.25, 0.75)]
    data = b""
    for step in (0, 20):
        title = b"GMX_trn_file"
        data += struct.pack(">2i", 1993, 13) + struct.pack(">i", len(title)) + title
        block = 3 * 2 * width
        data += struct.pack(
            ">13i", 0, 0, 9 * width, 0, 0, 0, 0, block, block, 0, 2, step, 0
        )
        data += struct.pack(f">2{code}", step * 0.002, 0)
        data += struct.pack(f">9{code}", 2.5, 0, 0, 0, 2.5, 0, 0, 0, 2.5)
        data += struct.pack(f">6{code}", *(c for p in points for c in p))
        data += struct.pack(f">6{code}", *([9.0] * 6))
    path = tmp_path / "run.trr"
    path.write_bytes(data)
    assert list(_fluid.trr_frames(path)) == [(0, 2.5, points), (20, 2.5, points)]
    path.write_bytes(data[: -60 * (2 if wide else 1)])
    with pytest.raises((ValueError, struct.error)):
        list(_fluid.trr_frames(path))
    path.write_bytes(b"\0" * 80)
    with pytest.raises(ValueError, match="Not a GROMACS"):
        list(_fluid.trr_frames(path))


def _xyz(
    path: Path, f: Fluid, frames: list[tuple[int, tuple[tuple[float, ...], ...]]]
) -> None:
    with path.open("w", encoding="ascii") as out:
        for step, points in frames:
            _fluid._frame(out, f, step, f.side, iter(points))


def test_radial_distribution_of_known_structures(tmp_path: Path) -> None:
    pytest.importorskip("numpy")
    f = argon(512, 4.0)
    path = tmp_path / "t.xyz"
    draw = random.Random(3)
    gas = [
        (s, tuple(tuple(draw.uniform(0, 4) for _ in range(3)) for _ in range(512)))
        for s in range(20)
    ]
    _xyz(path, replace(f), gas)
    g = _fluid.radial(path, 0, bins=20)
    # Uncorrelated points give one everywhere, within the counting error.
    assert all(abs(v - 1) < 0.05 for r, v in g if r > 0.5)
    # A cubic lattice of spacing 0.5 nm has six neighbours there and none closer.
    _xyz(path, f, [(0, f.positions)])
    g = _fluid.radial(path, 0, bins=100)
    shell = [(r, v) for r, v in g if v]
    assert shell[0][0] == pytest.approx(0.5, abs=0.02)
    width = 0.02
    count = sum(
        v * 512 / 64 * 4 / 3 * math.pi * ((r + width / 2) ** 3 - (r - width / 2) ** 3)
        for r, v in shell
        if r < 0.6
    )
    assert count == pytest.approx(6, rel=0.01)


def test_impossible_requests_are_refused() -> None:
    f = argon()
    for change, message in (
        (dict(side=1.7), "Use more atoms"),
        (dict(ensemble="NPT"), "NPT needs a pressure"),
        (dict(pressure=1.0), "NPT needs a pressure"),
        (dict(steps=105), "multiples of the stride"),
        (dict(seed=0), "seed"),
        (dict(cores=0), "cores"),
        (dict(positions=f.positions[:1]), "2 to"),
    ):
        with pytest.raises(ValueError, match=message):
            replace(f, **change)


def test_inconsistent_output_is_refused() -> None:
    f = replace(argon(), steps=20)
    k = f.degrees * R * 85 / 2
    good = Series.empty()
    for step in (0, 10, 20):
        good.add(step, 85.0, 1.0, -1000.0, k, f.side**3)
    _fluid._check(f, good)
    short = Series.empty()
    short.add(0, 85.0, 1.0, -1000.0, k, f.side**3)
    with pytest.raises(ValueError, match="every requested sample"):
        _fluid._check(f, short)
    good.kinetic[1] *= 648 / 645  # a wrong count of the kinetic modes
    with pytest.raises(ValueError, match="degrees of freedom"):
        _fluid._check(f, good)
    good.kinetic[1] = k
    good.volume[2] = 1.6**3
    with pytest.raises(ValueError, match="box shrank"):
        _fluid._check(f, good)
    with pytest.raises(ValueError, match="nonfinite"):
        good.add(30, float("nan"), 1.0, 1.0, 1.0, 1.0)


@pytest.mark.skipif(not INSTALLED["OpenMM"], reason="OpenMM is not installed")
def test_openmm_moves_atoms_with_the_sampled_model(tmp_path: Path) -> None:
    """The fast force and the exact one must be the same truncated potential."""
    mm = pytest.importorskip("openmm")
    f = replace(argon(), ensemble="NVT", steps=2000, frame_stride=2000)
    ENGINES["OpenMM"](f, tmp_path)
    system = mm.XmlSerializer.deserialize((tmp_path / "system.xml").read_text())
    state = mm.XmlSerializer.deserialize((tmp_path / "final.xml").read_text())
    context = mm.Context(
        system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference")
    )
    context.setPositions(state.getPositions())
    fast, exact = (
        context.getState(getForces=True, groups={g}).getForces(asNumpy=True)._value
        for g in (0, 1)
    )
    assert abs(exact).max() > 100
    assert abs(fast - exact).max() < 1e-6 * abs(exact).max()


@pytest.mark.skipif(not INSTALLED["OpenMM"], reason="OpenMM is not installed")
def test_openmm_chain_controls_the_right_modes(tmp_path: Path) -> None:
    """Counting 3N modes instead of 3N-3 would hold this small system at 87.2 K."""
    f = replace(argon(40, 1.8), ensemble="NVT", steps=50_000, frame_stride=50_000)
    t = ENGINES["OpenMM"](f, tmp_path).series.temperature[500:]
    assert math.fsum(t) / len(t) == pytest.approx(85, abs=1)


@pytest.mark.parametrize("change, passes", [(0.04, True), (0.06, False), (-0.06, False)])
def test_nve_energy_must_be_conserved(change: float, passes: bool) -> None:
    f = replace(argon(), steps=20)
    k = f.degrees * R * 85 / 2
    series = Series.empty()
    for step, u in ((0, -1000.0), (10, -1000 + change * k), (20, -1000.0)):
        series.add(step, 85.0, 1.0, u, k, f.side**3)
    if passes:
        _fluid._check(f, series)
    else:
        with pytest.raises(ValueError, match="total energy changed"):
            _fluid._check(f, series)
    # A thermostat exchanges energy, so the rule is for NVE alone.
    _fluid._check(replace(f, ensemble="NVT"), series)


def test_models_reproduce_the_critical_temperature() -> None:
    """Tc* = 1.0779 for this potential, against measured critical points in K."""
    measured = {"argon": 150.7, "krypton": 209.5, "xenon": 289.7, "methane": 190.6}
    for model in MODELS:
        if model.model == "Vrabec-2006":
            assert 1.0779 * model.epsilon_kelvin == pytest.approx(
                measured[model.substance], rel=0.02
            )


def test_sources_are_packaged_for_offline_use() -> None:
    assert all(m.source.count("https://doi.org/") == 1 for m in MODELS)
