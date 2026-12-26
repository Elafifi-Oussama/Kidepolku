"""Every engine tool is listed, native lines stay inside safe limits and tools read the
same molecules on every engine. Tool results are compared with calculations made here."""

import json
import shutil
from importlib.util import find_spec
from pathlib import Path
from typing import Any

import pytest

from kidepolku import Study, StudyError
from kidepolku import _catalogue as catalogue
from kidepolku import _tools as runner
from kidepolku._translate import groups_of
from kidepolku.studio._server import _ASSETS, Session

np: Any = pytest.importorskip("numpy")
GMX = bool(shutil.which("gmx"))
LMP = bool(shutil.which("lmp"))
OMM = find_spec("openmm") is not None
gmx = pytest.mark.skipif(not GMX, reason="needs GROMACS")
lmp = pytest.mark.skipif(not LMP, reason="needs LAMMPS")
omm = pytest.mark.skipif(not OMM, reason="needs OpenMM")
WATER = """\
study: simulation
molecule water: 120
  model: SPC/E
density: 0.997 g/cm3
cutoff: 0.7 nm
temperature: 300 K
minimize: 200
sample: 20 fs
frames: 50
stage warm: 0.2 ps
  ensemble: NVT
stage run: 1 ps
  ensemble: NVT
"""
XENON = """\
study: simulation
molecule xe: 108
  atoms: element sigma[nm] epsilon[K]
    Xe 0.396 228
density: 2.8 g/cm3
cutoff: 0.95 nm
tail: no
temperature: 170 K
timestep: 5 fs
sample: 50 fs
ensemble: NVE
time: 1 ps
engine: LAMMPS
"""


# The list of tools


def test_every_engine_is_listed_and_every_reference_exists() -> None:
    shipped = {
        (engine, kind, name)
        for engine, shelf in catalogue._shipped().items()
        for kind, name, _ in shelf["tools"]
    }
    assert {e for e, _, _ in shipped} == set(catalogue.ENGINES)
    assert len(shipped) > 2500
    assert sum(k == "command" and e == "GROMACS" for e, k, _ in shipped) == 101
    for (engine, kind), names in catalogue.CHECKED.items():
        assert {(engine, kind, n) for n in names} <= shipped
    named = {(e, k, n) for (e, k), names in catalogue.CHECKED.items() for n in names}
    assert named >= catalogue.WRITTEN
    for key, names in catalogue._about().items():
        engine, kind = key.split(" ", 1)
        assert {(engine, kind, n) for n in names} <= shipped
    seen = set()
    for topic in catalogue.topics():
        assert {tuple(t) for t in topic["tools"]} <= shipped, topic["id"]
        assert topic["en"] and any("\u0600" <= c <= "\u06ff" for c in topic["ar"])
        seen.add(topic["id"])
    assert len(seen) == len(catalogue.topics())


def test_search_in_both_languages() -> None:
    names = [(t.engine, t.name) for t in catalogue.search("لزوجة")]
    assert ("GROMACS", "tcaf") in names and ("LAMMPS", "viscosity") in names
    assert set(names) <= {(t.engine, t.name) for t in catalogue.search("viscosity")}
    assert catalogue.search("msd")[0].name == "msd"
    assert not catalogue.search("no such tool anywhere")
    assert {t.engine for t in catalogue.search("", "XTB")} == {"XTB"}
    with pytest.raises(ValueError, match="unknown engine"):
        catalogue.shelf("Gaussian")


def test_an_absent_engine_uses_the_shipped_list(monkeypatch: pytest.MonkeyPatch) -> None:
    def missing() -> Any:
        raise FileNotFoundError("cp2k")

    monkeypatch.setitem(catalogue._ASK, "CP2K", missing)
    monkeypatch.setattr(catalogue, "_present", lambda engine: False)
    catalogue.shelf.cache_clear()
    try:
        shelf = catalogue.shelf("CP2K")
        assert not shelf.installed and len(shelf.tools) > 500
    finally:
        catalogue.shelf.cache_clear()


@gmx
def test_the_installed_gromacs_describes_itself() -> None:
    shelf = catalogue.shelf("GROMACS")
    kinds = {t.name: t for t in shelf.tools}
    assert shelf.installed and kinds["bar"].route == "program"
    assert kinds["pdb2gmx"].route == "written"
    assert kinds["mdrun"].route == "word" and kinds["free-energy"].route == "native"
    flags = {o.flag: o for o in runner.options("covar")}
    assert flags["-v"].kind == "output" and flags["-f"].types[:2] == (".xtc", ".trr")


# Native lines


def refuse(text: str, match: str) -> None:
    with pytest.raises(StudyError, match=match):
        Study.parse(text)


@pytest.mark.parametrize(
    ("line", "why"),
    [
        ("shell rm x", "not passed on"),
        ("python f file x.py", "not passed on"),
        ("include other.in", "not passed on"),
        ("run 100", "not passed on"),
        ("timestep 5", "not passed on"),
        ("fix a all python/invoke 1 end_of_step f", "Python code"),
        ("variable x python f", "Python code"),
        ("dump d all movie 10 x.mpg type type", "other programs"),
        ("dump d all atom 10 'x;touch y;.gz'", "other programs"),
        ("dump d all atom 10 /home/x/y", "leaves the run folder"),
        ("dump d all atom 10 ../y", "leaves the run folder"),
        ("dump d all atom 10 C:\\y", "leaves the run folder"),
        ("fix move all nve", "uses the name"),
        ("unfix fixed", "uses the name"),
        ("compute s all mliap mliappy linear 1 1", "hold code"),
    ],
)
def test_lammps_lines_that_are_refused(line: str, why: str) -> None:
    refuse(f"{WATER}native LAMMPS:\n  {line}\n", why)


@pytest.mark.parametrize(
    ("lines", "why"),
    [
        ("import os", "Import is not allowed"),
        ("x = open('a')", "'open' is unknown"),
        ("x = mm.XmlSerializer", "not a force"),
        ("x = mm.PythonForce(1)", "not a force"),
        ("m = mm", "only before a force"),
        ("x = system.__class__", "not allowed"),
        ("x = 'a'.format(1)", "not allowed"),
        ("x = mm.CustomExternalFroce('z')", "Did you mean CustomExternalForce"),
        ("system.removeForce(0)", "Use system.addForce"),
        ("system = 1", "a name that Kidepolku provides"),
        ("x = (", "not complete Python"),
        ("x = lambda: 1", "Lambda is not allowed"),
        ("while 1: x = 2", "While is not allowed"),
    ],
)
def test_openmm_lines_that_are_refused(lines: str, why: str) -> None:
    refuse(f"{WATER}native OpenMM:\n  {lines}\n", why)


def test_native_lines_need_a_place_and_an_engine() -> None:
    refuse(f"{WATER}native:\n  fix a all momentum 1 linear 1 1 1\n", "with a name")
    refuse(f"{WATER}native Gaussian:\n  x\n", "is unknown")
    refuse(f"{WATER}native LAMMPS: fix a all nve\n", "write the native lines below")
    refuse(f"{WATER}native GROMACS:\n  no-such-option = 1\n", "has no option")
    refuse(f"{WATER}native GROMACS:\n  pull\n", "name = value")
    refuse(f"{WATER}  native LAMMPS:\n    pair_style lj/cut 7\n", "of the whole study")


def test_native_lines_never_contradict_a_word() -> None:
    study = Study.parse(f"{WATER}native GROMACS:\n  Tau_T = 1\nengine: GROMACS\n")
    with pytest.raises(StudyError, match="Change the word coupling"):
        study.translate("GROMACS")


def test_engines_without_native_lines_are_left_out() -> None:
    study = Study.parse(f"{WATER}native LAMMPS:\n  compute v all vacf\n")
    assert set(study.left_out()) == {"OpenMM", "GROMACS"}
    report = study.check()
    assert report.ok and any("not compared with an" in f.message for f in report.findings)
    deck = study.translate("LAMMPS").files["in.lammps"]
    assert deck.count("compute v all vacf") == deck.count("uncompute v") == 2
    assert "vacf" not in study.translate("LAMMPS").files["in.verify"]
    assert "native LAMMPS:\n  compute v all vacf" in study.text()
    assert Study.parse(study.text()).setup().native == study.setup().native


def test_a_plumed_file_with_its_own_code_is_refused(tmp_path: Path) -> None:
    (tmp_path / "plumed.dat").write_text("LOAD FILE=mine.cpp\n")
    text = f"{XENON}native LAMMPS:\n  fix p all plumed plumedfile plumed.dat\n"
    study = Study.parse(text, tmp_path)
    with pytest.raises(StudyError, match="loads its own program code"):
        study.run(output=tmp_path / "runs")


def test_a_plumed_file_is_read_under_any_name(tmp_path: Path) -> None:
    (tmp_path / "bias.dat").write_text("LOAD FILE=mine.cpp\n", encoding="ascii")
    text = f"{XENON}native LAMMPS:\n  fix p all plumed plumedfile bias.dat outfile p.log\n"
    with pytest.raises(StudyError, match="own program code"):
        Study.parse(text, tmp_path).run(output=tmp_path / "runs")


@lmp
def test_studio_accepts_native_lines(tmp_path: Path) -> None:
    session = Session(tmp_path, None, True)
    try:
        for native in ("native LAMMPS:\n  fix p all addforce 1 0 0\n", ""):
            stage = "stage late: 1 ps\n  ensemble: NVE\n  native LAMMPS:\n    compute v all vacf\n"
            review = session.dispatch(
                "language-check",
                {"text": XENON.replace("time: 1 ps\n", "") + stage + native},
            )
            assert review["ticket"] and review["engines"] == ("LAMMPS",)
        outside = f"{XENON}molecule a: 1\n  file: ../a.sdf\n"
        with pytest.raises(ValueError, match="Add file"):
            session.dispatch("language-check", {"text": outside})
    finally:
        session.pool.shutdown()


@lmp
def test_a_native_mie_potential_repeats_lennard_jones(tmp_path: Path) -> None:
    # Mie 12-6 is Lennard-Jones, so the whole trajectory must be the same. LAMMPS draws new
    # velocities from the last digits of minimized positions, so this start is not minimized.
    text = XENON + "minimize: 0\n"
    plain = Study.parse(text).run(output=tmp_path)[0]
    epsilon, sigma = 228 * 0.00831446261815324 / 4.184, 3.96
    native = (
        "native LAMMPS:\n  pair_style mie/cut 9.5\n"
        f"  pair_coeff 1 1 {epsilon!r} {sigma} 12 6\n  pair_modify tail no\n"
    )
    mie = Study.parse(text + native).run(output=tmp_path)[0]
    rows = [
        np.loadtxt(
            r.directory / "series.csv", delimiter=",", skiprows=1, usecols=range(1, 7)
        )
        for r in (plain, mie)
    ]
    assert np.allclose(rows[0], rows[1], rtol=1e-6)
    assert any("NOT compared" in n for n in mie.notes)
    assert any("neither the energy nor the forces" in n for n in mie.notes)
    assert "mie/cut" in (mie.directory / "in.lammps").read_text()


@omm
def test_a_native_openmm_force_acts_on_the_named_atoms(tmp_path: Path) -> None:
    # A strong spring holds one atom. Equipartition gives its mean square displacement.
    native = """\
native OpenMM:
  spring = mm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
  for name in ("k", "x0", "y0", "z0"):
      spring.addPerParticleParameter(name)
  spring.addParticle(atoms["xe"][0], [4000.0, 0.2, 0.2, 0.2])
  system.addForce(spring)
"""
    text = XENON.replace("LAMMPS", "OpenMM").replace("NVE", "NVT").replace("1 ps", "10 ps")
    run = Study.parse(text + native).run(output=tmp_path)[0]
    x = _positions(run.directory, "run")
    late = x[len(x) // 2 :, 0]
    # sqrt(kT / k) is 0.019 nm. A free atom of the liquid moves far more than 0.1 nm.
    assert np.abs(late - 0.2).max() < 0.1
    assert "xe" in (run.directory / "native.py").read_text()


def _positions(folder: Path, stage: str) -> Any:
    return np.array([f[3] for f in runner._frames(folder / "trajectory.xyz", stage)])


# Tools on finished runs


def test_requests_are_checked_before_a_run() -> None:
    refuse(f"{WATER}tool mssd: -sel water\n", "Did you mean msd")
    refuse(f"{WATER}tool mdrun:\n", "Use the words of the study")
    refuse(f"{WATER}tool msd: -o /tmp/x.xvg\n", "without a folder")
    refuse(f"{WATER}tool msd: -o ../x.xvg\n", "without a folder")
    refuse(f"{WATER}tool rms:\n  group: water\n", "options and groups")
    study = Study.parse(f'{WATER}tool rdf: -ref "x < 1" -sel water_O\n')
    assert study.tools[0].options == ("-ref", "x < 1", "-sel", "water_O")
    assert Study.parse(study.text()).tools == study.tools


def test_trr_files_are_read_back(tmp_path: Path) -> None:
    from kidepolku._fluid import trr_frames

    x = np.random.default_rng(1).random((3, 7, 3))
    box = [3.0, 0, 0, 0, 4.0, 0, 0, 0, 5.0]
    made = iter([(i * 5, i * 0.01, box, x[i]) for i in range(3)])
    assert runner._write_trr(tmp_path / "a.trr", made) == 3
    found = list(trr_frames(tmp_path / "a.trr", sides=True))
    assert [f[0] for f in found] == [0, 5, 10]
    assert found[0][1] == (3.0, 4.0, 5.0)
    assert np.allclose([f[2] for f in found], x, atol=1e-6)


@pytest.fixture(scope="module")
def finished(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Run water on every installed engine with one tool."""
    folder = tmp_path_factory.mktemp("tools")
    text = f"{WATER}tool msd: -sel water_O -trestart 0.1\nengine: all\n"
    run = Study.parse(text).run(output=folder)
    assert not run.failures
    return run.directory


@gmx
@pytest.mark.parametrize("engine", ("LAMMPS", "OpenMM", "GROMACS"))
def test_tools_agree_with_calculations_made_here(finished: Path, engine: str) -> None:
    folder = finished / engine
    if not folder.is_dir():
        pytest.skip(f"needs {engine}")
    setup = Study.read(finished / "request.study").setup()
    frames = list(runner._frames(folder / "trajectory.xyz", "run"))
    x = np.array([f[3] for f in frames])
    box = np.array([[f[2][0], f[2][4], f[2][8]] for f in frames])
    groups = {k: np.array(v) for k, v in groups_of(setup).items()}
    oxygen = groups["water_O"]

    # Mean squared displacement after removing the jumps through the walls.
    path = x[:, oxygen].copy()
    for i in range(1, len(path)):
        d = path[i] - path[i - 1]
        path[i] = path[i - 1] + d - box[i] * np.rint(d / box[i])
    every = round(0.1 / (frames[1][1] - frames[0][1]))
    mine = [
        np.mean(
            [
                ((path[o + lag] - path[o]) ** 2).sum(-1).mean()
                for o in range(0, len(path) - lag, every)
            ]
        )
        for lag in range(len(path))
    ]
    record = json.loads((folder / "tools/001-msd/tool.json").read_text())
    assert record["checked"] is False and any("cm^2/s" in t for t in record["reported"])
    plot = runner.read_xvg(folder / "tools/001-msd/msdout.xvg")[0]
    assert np.allclose(plot.columns[1], mine, atol=5e-6)

    # Hydrogen bonds: 0.35 nm between oxygens and 30 degrees at the donor.
    request = runner.checked(runner.Request("hbond", ("-r", "water", "-t", "water")))
    count = runner.analyze(request, setup, engine, folder)
    assert count.lines[0] == "Selection 'water' has 120 acceptors and 120 donors."
    for i in range(0, len(x), 10):
        assert count.plots[0].columns[1][i] == _bonds(x[i], box[i], groups)

    # Inputs that another version left behind are not used. These lack the elements.
    ready = folder / "tools/input/ready.json"
    top = folder / "tools/input/system.top"
    ready.write_text(ready.read_text().replace('"kidepolku": "', '"kidepolku": "0.0-'))
    top.write_text("")
    assert runner.analyze(request, setup, engine, folder).lines == count.lines
    assert top.read_text() and "0.0-" not in ready.read_text()

    # Dipole of the box, which needs the charges of every atom in the right order.
    charge = np.array([s.charge for s in setup.sites])
    total = np.einsum("fai,a->fi", x, charge) * 48.0320471
    request = runner.checked(runner.Request("dipoles", (), ("System",)))
    made = runner.analyze(request, setup, engine, folder)
    assert np.allclose(np.array(made.plots[0].columns[1:4]).T, total, atol=0.02)


def _bonds(x: Any, box: Any, groups: dict[str, Any]) -> int:
    oxygen = x[groups["water_O"]]
    d = oxygen[:, None] - oxygen[None]
    d -= box * np.rint(d / box)
    far = np.sqrt((d * d).sum(-1))
    np.fill_diagonal(far, np.inf)
    count = 0
    for name in ("water_H1", "water_H2"):
        arm = x[groups[name]] - oxygen
        arm -= box * np.rint(arm / box)
        arm /= np.linalg.norm(arm, axis=1)[:, None]
        cosine = -(d * arm[:, None]).sum(-1) / far
        count += int(((far < 0.35) & (cosine >= np.cos(np.radians(30)))).sum())
    return count


@gmx
def test_tools_explain_what_is_missing(finished: Path) -> None:
    setup = Study.read(finished / "request.study").setup()
    engine = "OpenMM" if OMM else "GROMACS"
    folder = finished / engine

    def ask(name: str, *options: str, groups: tuple[str, ...] = ()) -> Any:
        request = runner.checked(runner.Request(name, options, groups))
        return runner.analyze(request, setup, engine, folder)

    with pytest.raises(RuntimeError, match="Write them in order"):
        ask("rms")
    if engine == "OpenMM":
        with pytest.raises(ValueError, match="does not have"):
            ask("energy", groups=("Potential",))
    with pytest.raises(ValueError, match=r"needs eigenvec\.trr"):
        ask("anaeig")
    # One tool reads what the one before it wrote.
    ask("covar", groups=("water_O", "water_O"))
    assert ask("anaeig", "-proj", "p.xvg", groups=("water_O", "water_O")).plots
    with pytest.raises(RuntimeError, match="Unknown command-line option"):
        ask("sasa", "-surfac", "water")


@pytest.mark.skipif(not (GMX and LMP), reason="needs GROMACS and LAMMPS")
def test_a_failing_tool_keeps_the_simulation(tmp_path: Path) -> None:
    text = f"{WATER}tool energy:\n  groups: Potential\nengine: LAMMPS\n"
    run = Study.parse(text).run(output=tmp_path)
    assert run[0]["temperature"].value > 0 and not run[0].tools
    assert any(n.startswith("tool energy FAILED") for n in run[0].notes)


# Studio


def test_studio_lists_searches_and_guards(tmp_path: Path) -> None:
    session = Session(tmp_path, None, True)
    data = session.dispatch("tools-shelves", {})
    assert sum(e["count"] for e in data["engines"]) > 2500 and data["studies"] == []
    ask: dict[str, object] = dict(text="", engine="", topic="freeenergy", start=0)
    rows = session.dispatch("tools-search", ask)["rows"]
    assert {"wham", "Metadynamics", "colvars"} <= {r["name"] for r in rows}
    page = session.dispatch("tools-search", ask | {"topic": "", "engine": "LAMMPS"})
    assert page["total"] > 600 and len(page["rows"]) == 60
    for bad in (
        ask | {"start": "0"},
        ask | {"engine": "../x"},
        ask | {"topic": "x"},
        ask | {"text": "x" * 81},
    ):
        with pytest.raises(ValueError):
            session.dispatch("tools-search", bad)
    run: dict[str, object] = dict(
        study="../../etc", engine="LAMMPS", name="msd", options="", groups=""
    )
    for bad in (run, run | {"study": "001"}, run | {"engine": "/x", "study": "001"}):
        with pytest.raises(ValueError):
            session.dispatch("tools-run", bad)
        with pytest.raises(ValueError):
            session.dispatch("tools-frames", {k: bad[k] for k in ("study", "engine")})
    for name, _ in _ASSETS.values():
        folder = Path(__file__).parents[1] / "src/kidepolku/studio"
        assert (folder / name).is_file()


@gmx
def test_studio_runs_a_tool_and_shows_the_box(finished: Path, tmp_path: Path) -> None:
    shutil.copytree(finished, tmp_path / "studies/001")
    session = Session(tmp_path, None, True)
    (study,) = session.dispatch("tools-shelves", {})["studies"]
    assert study["groups"][:3] == ["System", "water", "water_O"]
    engine = study["engines"][0]
    asked = dict(study="001", engine=engine, name="rdf", groups="")
    made = session.dispatch(
        "tools-run", asked | {"options": "-ref water_O -sel water_O -bin 0.01"}
    )
    assert made["plots"][0]["names"] == ("water_O",) and "Saved" not in made["screen"]
    assert made["line"] == "tool rdf: -ref water_O -sel water_O -bin 0.01"
    with pytest.raises(ValueError, match="without a folder"):
        session.dispatch("tools-run", asked | {"options": "-o /tmp/x.xvg"})
    data = session.dispatch("tools-frames", dict(study="001", engine=engine))
    assert data["atoms"] == 360 and len(data["frames"]) == len(data["times"]) <= 60
    assert data["frames"][0].count("\n") == 362
    shown = session.dispatch("language-open", {"id": "001"})
    assert shown["results"][0]["tools"][0]["plots"][0]["columns"]
