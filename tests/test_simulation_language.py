"""The general simulation study keeps its meaning on every classical engine."""

import json
import math
import shutil
import subprocess
import sys
from importlib import import_module
from importlib.util import find_spec
from pathlib import Path
from threading import Event

import pytest

from kidepolku import Study, StudyError, _md
from kidepolku._fluid import Stopped
from kidepolku._reference import energies
from kidepolku._translate import limits, translate
from kidepolku.study import TEMPLATES

np = pytest.importorskip("numpy")
FOUND = {
    "LAMMPS": bool(shutil.which("lmp")),
    "OpenMM": bool(find_spec("openmm")),
    "GROMACS": bool(shutil.which("gmx")),
}
ENGINES = [
    pytest.param(name, marks=pytest.mark.skipif(not found, reason=f"{name} is missing"))
    for name, found in FOUND.items()
]
openff = pytest.mark.skipif(
    not (find_spec("openff") and find_spec("openmm")), reason="openff"
)

HEAD = "study: simulation\nensemble: NVE\ntemperature: 300 K\ntime: 0.02 ps\nminimize: 0\n"
WATER = "molecule w: 220\n  model: SPC/E\n"
# A united-atom butane in the units of the literature, with a phase that is no multiple of 180.
BUTANE = """\
molecule but: 60
  atoms: name element charge[e] sigma[A] epsilon[K] mass[u] x[A] y[A] z[A]
    C1 C 0.1 3.75 98 15.035 0 0 0
    C2 C -0.1 3.95 46 14.027 1.54 0 0
    C3 C -0.1 3.95 46 14.027 2.12 1.43 0
    C4 C 0.1 3.75 98 15.035 3.66 1.43 0.3
  bonds: length[A] k[kcal/mol/A2]
    C1 C2 1.54 520
    C2 C3 1.54 520
    C3 C4 1.54 520
  angles: angle[deg] k[kcal/mol/rad2]
    C1 C2 C3 114 124.2
    C2 C3 C4 114 124.2
  dihedrals: n phase[deg] k[kcal/mol]
    C1 C2 C3 C4 1 0 0.705
    C1 C2 C3 C4 3 37.5 1.573
"""
CUSTOM = (
    HEAD + "timestep: 1 fs\nsample: 10 fs\nmixing: geometric\npairs14: 0.5 0.75\n"
    "box: 2.4 2.6 3.4 nm\n" + BUTANE
)
SHIFTED = """\
vdw: shift
box: 2.3 nm
molecule ar: 100
  atoms: element sigma[nm] epsilon[K]
    Ar 0.3405 119.8
molecule kr: 80
  atoms: element sigma[nm] epsilon[K]
    Kr 0.36 171
"""


def _energies(study: Study, engine: str, folder: Path) -> dict[str, float]:
    setup = study.setup()
    folder.mkdir(exist_ok=True)
    _md.write(translate(setup, engine), folder)
    return _md._verify(setup, engine, folder, None)


# The words


def test_template_and_round_trip() -> None:
    study = Study.parse(TEMPLATES["fluid"].replace("study: fluid", "study: fluid"))
    assert study.kind == "fluid"  # The older kinds keep their meaning.
    study = Study.parse(CUSTOM)
    again = Study.parse(study.text())
    assert again.text() == study.text()
    a, b = study.setup(), again.setup()
    assert a.contents == b.contents
    assert np.array_equal(a.positions, b.positions)
    assert np.array_equal(a.velocities, b.velocities)


def test_units_become_one_model() -> None:
    kind = Study.parse(CUSTOM).setup().contents[0][0]
    assert kind.sites[0].sigma == pytest.approx(0.375)
    # 98 K times the gas constant, and 520 kcal/mol/A2 times 4.184 J/cal and 100 A2/nm2.
    assert kind.sites[0].epsilon == pytest.approx(98 * 8.31446261815324e-3)
    assert kind.bonds[0][2:] == pytest.approx((0.154, 520 * 418.4))
    assert kind.angles[0][3:] == pytest.approx((114, 124.2 * 4.184))
    assert kind.torsions[1][4:] == pytest.approx((3, 37.5, 1.573 * 4.184))


@pytest.mark.parametrize(
    "text, message",
    [
        (HEAD + "box: 3 nm\n", "molecule"),
        (HEAD + WATER, "density"),
        (HEAD + "box: 2.1 nm\ndensity: 1 g/cm3\n" + WATER, "density"),
        (HEAD + "box: 1.5 nm\n" + WATER, "cutoff"),
        (HEAD + "box: 3 nm\ncutof: 1 nm\n" + WATER, "Did you mean cutoff"),
        (HEAD + "box: 3 nm\n" + WATER.replace("SPC/E", "TIP4P"), "TIP4P"),
        (HEAD + "box: 3 nm\nthermostat: berendsen\n" + WATER, "thermostat"),
        (CUSTOM.replace("epsilon[K]", "epsilon[nm]"), "epsilon"),
        (CUSTOM.replace("epsilon[K]", "epsilon"), "epsilon"),
        (CUSTOM.replace("C3 C4 1.54 520", "C3 C9 1.54 520"), "C9"),
        (CUSTOM.replace("pairs14: 0.5 0.75\n", ""), "pairs14"),
        (CUSTOM.replace("C1 C 0.1", "C1 C 0.2"), "charge"),
        (HEAD + "box: 3 nm\nmolecule e: 5\n  smiles: CCO\n", "forcefield"),
        (HEAD + "box: 3 nm\ncoordinates: \\\\server\\x.xyz\n" + WATER, "Network paths"),
        (HEAD + "box: 3 nm\nstage a: 1 ps\n  ensemble: NVT\n" + WATER, "stage"),
    ],
)
def test_mistakes_are_explained(text: str, message: str) -> None:
    with pytest.raises(StudyError, match=message):
        Study.parse(text)


def test_unsupported_methods_are_never_replaced() -> None:
    bath = HEAD.replace("NVE", "NVT") + "box: 2.5 nm\nthermostat: v-rescale\n" + WATER
    study = Study.parse(bath)
    assert "v-rescale" in limits(study.setup(), "OpenMM")[0]
    with pytest.raises(StudyError, match="v-rescale"):
        study.translate("OpenMM")
    assert set(study.left_out()) == {"OpenMM"}
    assert "OpenMM is left out" in str(study.check())
    alone = Study.parse(bath, engine="OpenMM")
    assert not alone.check().ok
    two = Study.parse(HEAD + "box: 2.5 nm\n" + WATER + "molecule t: 10\n  model: TIP3P\n")
    assert "one kind of rigid" in limits(two.setup(), "GROMACS")[0]


# The reference


def test_reference_knows_rock_salt() -> None:
    side = 4 * 0.282
    points = [
        (i, j, k) for i in range(4) for j in range(4) for k in range(4)
    ]  # Alternating charges on a cubic grid.
    rows = [(i * 0.282, j * 0.282, k * 0.282) for i, j, k in points]
    order = sorted(range(64), key=lambda n: sum(points[n]) % 2)
    text = (
        HEAD
        + f"box: {side} nm\ncutoff: 0.5 nm\nmolecule na: 32\n  atoms: element charge[e] "
        "sigma[nm] epsilon[kJ/mol]\n    Na 1 0.1 0\nmolecule cl: 32\n"
        "  atoms: element charge[e] sigma[nm] epsilon[kJ/mol]\n    Cl -1 0.1 0\n"
    )
    study = Study.parse(text)
    from dataclasses import replace

    setup = replace(study.setup(), positions=np.array([rows[n] for n in order]))
    per_pair = energies(setup)["coulomb"] / 32
    # e^2 N_A / (4 pi eps0) in kJ/mol nm, CODATA 2022.
    coulomb = 1.602176634e-19**2 * 6.02214076e23 / (4 * math.pi * 8.8541878188e-12) * 1e6
    assert per_pair * 0.282 / -coulomb == pytest.approx(1.7475645946, abs=2e-8)


# The engines


@pytest.mark.parametrize("engine", ENGINES)
@pytest.mark.parametrize(
    "text",
    [
        pytest.param(HEAD + "density: 0.997 g/cm3\ncutoff: 0.8 nm\n" + WATER, id="water"),
        pytest.param(CUSTOM, id="custom"),
        pytest.param(HEAD + SHIFTED, id="shifted"),
        pytest.param(
            HEAD + "mixing: geometric\n" + SHIFTED.replace("shift", "cut"), id="tail"
        ),
    ],
)
def test_starting_energy(engine: str, text: str, tmp_path: Path) -> None:
    study = Study.parse(text)
    exact = energies(study.setup())
    found = _energies(study, engine, tmp_path / engine)
    rows = _md.compare(study.setup(), found, exact)
    assert {r.term for r in rows} == set(exact)
    assert all(r.ok for r in rows), rows


@openff
@pytest.mark.parametrize("engine", ENGINES)
def test_any_molecule_from_smiles(engine: str, tmp_path: Path) -> None:
    text = (
        HEAD + "density: 0.7 g/cm3\nmolecule fa: 40\n  smiles: NC=O\n"
        "  forcefield: openff-2.2.1\n  charges: Gasteiger\nmolecule w: 150\n  model: SPC/E\n"
    )
    study = Study.parse(text)
    kind = study.setup().contents[0][0]
    assert kind.torsions and kind.impropers and kind.constraints()
    rows = _md.compare(
        study.setup(), _energies(study, engine, tmp_path / "x"), energies(study.setup())
    )
    assert all(r.ok for r in rows), rows


@openff
def test_missing_charge_program_is_named(monkeypatch: pytest.MonkeyPatch) -> None:
    tools = import_module("openff.toolkit.utils.toolkits")
    monkeypatch.setattr(tools.AmberToolsToolkitWrapper, "is_available", lambda *_: False)
    with pytest.raises(StudyError, match="needs AmberTools"):
        Study.parse(TEMPLATES["simulation"].replace("Gasteiger", "AM1-BCC"))


@pytest.mark.parametrize("engine", ENGINES)
def test_wrong_translation_is_caught(engine: str, tmp_path: Path) -> None:
    study = Study.parse(CUSTOM, engine=engine)
    good = translate(study.setup(), engine)
    changes = {
        "LAMMPS": ("system.data", "\n1 62.1 114\n", "\n1 62.2 114\n"),
        "GROMACS": ("system.top", "519.6528", "520.6528"),
        "OpenMM": ("model.json", "519.6528", "520.6528"),
    }
    name, old, new = changes[engine]
    assert old in good.files[name], good.files[name][:3000]
    wrong = dict(good.files, **{name: good.files[name].replace(old, new)})
    _md.write(type(good)(good.engine, wrong, good.commands, good.ledger), tmp_path)
    found = _md._verify(study.setup(), engine, tmp_path, None)
    rows = _md.compare(study.setup(), found, energies(study.setup()))
    assert [r.term for r in rows if not r.ok] == ["angles"]


@pytest.mark.parametrize("engine", ENGINES)
def test_small_error_in_a_charge_is_caught(engine: str, tmp_path: Path) -> None:
    """One part in five hundred on every charge is far above the numerical noise."""
    study = Study.parse(HEAD + "density: 0.997 g/cm3\ncutoff: 0.9 nm\n" + WATER)
    good = translate(study.setup(), engine)
    wrong = {
        name: text.replace("-0.8476", "-0.8494").replace("0.4238", "0.4247")
        for name, text in good.files.items()
    }
    assert wrong != good.files
    _md.write(type(good)(good.engine, wrong, good.commands, good.ledger), tmp_path)
    found = _md._verify(study.setup(), engine, tmp_path, None)
    rows = _md.compare(study.setup(), found, energies(study.setup()))
    assert [r.term for r in rows if not r.ok] == ["coulomb"]


SHORT = """\
study: simulation
density: 0.997 g/cm3
cutoff: 0.8 nm
temperature: 300 K
minimize: 100
rdf: w.O w.O
molecule w: 220
  model: SPC/E
stage warm: 0.4 ps
  ensemble: NVT
stage press: 0.4 ps
  ensemble: NPT
  pressure: 1 bar
stage hold: 1 ps
  ensemble: NVE
"""


@pytest.mark.parametrize("engine", ENGINES)
def test_stages_run_and_keep_every_file(engine: str, tmp_path: Path) -> None:
    run = Study.parse(SHORT, engine=engine).run(output=tmp_path)
    folder = run[0].directory
    checks = json.loads((folder / "verification.json").read_text())
    assert checks and all(c["ok"] for c in checks)
    names = {p.name for p in folder.iterdir()}
    assert {"translation.json", "series.csv", "trajectory.xyz", "rdf.csv"} <= names
    receipt = json.loads((folder / "provenance.json").read_text())
    assert receipt["fixed_distances"] == 660
    assert receipt["verified"] is True
    rows = (folder / "series.csv").read_text().splitlines()
    head = rows[0].split(",")
    hold = [dict(zip(head, r.split(","), strict=True)) for r in rows[1:]]
    hold = [r for r in hold if "hold" in r["stage"]]
    potential = next(h for h in head if h.startswith("potential"))
    kinetic = next(h for h in head if h.startswith("kinetic"))
    total = [float(r[potential]) + float(r[kinetic]) for r in hold]
    # Half a kelvin of drift in 1 ps would be 2.7 kJ/mol for these 660 rigid coordinates.
    assert max(total) - min(total) < 25
    again = Study.read(run.directory / "request.study")
    assert again.setup().contents == Study.parse(SHORT).setup().contents


@openff
def test_start_keeps_molecules_apart_and_whole() -> None:
    text = (
        HEAD + "density: 0.95 g/cm3\ncutoff: 0.8 nm\nmolecule w: 150\n  model: SPC/E\n"
        "molecule m: 12\n  smiles: CC(N)=O\n  forcefield: openff-2.2.1\n"
        "  charges: Gasteiger\n"
    )
    for seed in (204, 205, 215):  # These started with contacts below 0.11 nm once.
        setup = Study.parse(text, seed=seed).setup()
        owner = np.repeat(np.arange(162), [len(kind.sites) for kind, _ in setup.molecules])
        gap = setup.positions[:, None] - setup.positions[None]
        gap -= np.array(setup.box) * np.rint(gap / np.array(setup.box))
        near = np.sqrt((gap**2).sum(-1))[owner[:, None] != owner[None]]
        assert near.min() > 0.16
        water = setup.positions[:450].reshape(150, 3, 3)
        assert np.linalg.norm(water[:, 1] - water[:, 0], axis=1) == pytest.approx(0.1)


@pytest.mark.parametrize("engine", ENGINES)
@pytest.mark.parametrize("seed", [201, 209, 213, 223, 225])
def test_minimization_from_many_starts(engine: str, seed: int, tmp_path: Path) -> None:
    """GROMACS crashed on these seeds, and LAMMPS stayed far above the minimum."""
    text = (
        "study: simulation\ndensity: 0.997 g/cm3\ncutoff: 0.8 nm\ntemperature: 300 K\n"
        "molecule w: 216\n  model: SPC/E\nstage a: 0.2 ps\n  ensemble: NVT\n"
    )
    run = Study.parse(text, engine=engine, seed=seed).run(output=tmp_path)
    first = (run[0].directory / "series.csv").read_text().splitlines()[1].split(",")
    assert float(first[5]) < -9500  # kJ/mol. The liquid has -10100 at 300 K.


@pytest.mark.skipif(not FOUND["LAMMPS"], reason="lmp")
def test_lammps_constraints_follow_the_random_forces() -> None:
    """The other order heats rigid water by four kelvin at 2 fs."""
    text = SHORT.replace("minimize", "thermostat: langevin\nminimize")
    deck = translate(Study.parse(text).setup(), "LAMMPS").files["in.lammps"]
    first = deck.split("# ")[2]
    assert first.index("fix bath all langevin") < first.index("fix fixed all shake")
    assert first.index("unfix fixed") < first.index("fix fixed all shake")


@pytest.mark.skipif(not FOUND["OpenMM"], reason="openmm")
def test_openmm_script_stands_alone(tmp_path: Path) -> None:
    study = Study.parse(HEAD + SHIFTED)
    _md.write(study.translate("OpenMM"), tmp_path)
    code = (tmp_path / "run.py").read_text()
    assert "import kidepolku" not in code and "from kidepolku" not in code
    subprocess.run([sys.executable, "run.py", "verify"], cwd=tmp_path, check=True)
    found = json.loads((tmp_path / "verify.json").read_text())
    exact = energies(study.setup())["lennard-jones"]
    assert found["lennard-jones"] == pytest.approx(exact, rel=1e-6)


def test_ledger_names_a_line_that_exists() -> None:
    study = Study.parse(SHORT)
    for engine in ("LAMMPS", "GROMACS"):
        done = study.translate(engine)
        for entry in done.ledger:
            if engine == "LAMMPS" and entry.file == "in.lammps":
                assert entry.native in done.files[entry.file], entry
        assert {e.word for e in done.ledger} >= {"cutoff", "mixing", "molecule w"}


@pytest.mark.skipif(not all(FOUND.values()), reason="needs three engines")
def test_all_engines_with_one_left_out(tmp_path: Path) -> None:
    text = (
        HEAD.replace("NVE", "NVT") + "thermostat: v-rescale\nbox: 2.3 nm\n"
        "molecule ar: 100\n  atoms: element sigma[nm] epsilon[K]\n    Ar 0.3405 119.8\n"
    )
    run = Study.parse(text, engine="all").run(output=tmp_path)
    assert [r.engine for r in run] == ["LAMMPS", "GROMACS"]
    assert [name for name, _ in run.left_out] == ["OpenMM"]
    assert not run.failures
    assert "LEFT OUT" in str(run)


@pytest.mark.skipif(not FOUND["GROMACS"], reason="gmx")
def test_stop_ends_the_run(tmp_path: Path) -> None:
    stop = Event()
    stop.set()
    with pytest.raises(Stopped):
        Study.parse(HEAD + SHIFTED, engine="GROMACS", time="1000 ps").run(
            output=tmp_path, stop=stop
        )


def test_given_coordinates_are_used_and_kept(tmp_path: Path) -> None:
    rows = ["2", "two argon atoms", "Ar 1 2 3", "Ar 5 2 3"]
    (tmp_path / "two.xyz").write_text("\n".join(rows) + "\n")
    text = (
        HEAD + "box: 2.3 nm\ncoordinates: two.xyz\nmolecule ar: 2\n"
        "  atoms: element sigma[nm] epsilon[K]\n    Ar 0.3405 119.8\n"
    )
    (tmp_path / "two.study").write_text(text)
    study = Study.read(tmp_path / "two.study")
    assert study.setup().positions == pytest.approx(
        np.array([[0.1, 0.2, 0.3], [0.5, 0.2, 0.3]])
    )
    assert study._inputs() == ["two.xyz"]
    r = 0.4
    well = 119.8 * 8.31446261815324e-3
    pair = 4 * well * ((0.3405 / r) ** 12 - (0.3405 / r) ** 6)
    found = energies(study.setup())["lennard-jones"]
    from kidepolku._reference import tail

    assert found - tail(study.setup()) == pytest.approx(pair, rel=1e-12)
