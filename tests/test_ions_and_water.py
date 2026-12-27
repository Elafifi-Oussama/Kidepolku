"""Named ions, water that fills the box, and a box measured from the molecule."""

import math
import re
import shutil
import statistics
from importlib.resources import files
from importlib.util import find_spec
from pathlib import Path
from xml.etree import ElementTree

import pytest

from kidepolku import Study, StudyError, _md, _pack
from kidepolku._build import ION_MODELS
from kidepolku._prepare import Medium, compose, record
from kidepolku._reference import energies
from kidepolku._translate import translate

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
BOX = HEAD + "box: 2.4 nm\n"
WATER = "molecule water: 300\n  model: SPC/E\n"
SODIUM = "molecule sodium: 2\n  model: Na+\n"
CHLORIDE = "molecule chloride: 2\n  model: Cl-\n"
# A rigid tetrahedron without charges, so a study needs no force field package.
BALL = """\
molecule ball: 1
  atoms: name element sigma[nm] epsilon[kJ/mol] x[nm] y[nm] z[nm]
    C C 0.34 0.4 0 0 0
    F1 F 0.3 0.3 0.4 0 0
    F2 F 0.3 0.3 0 0.4 0
    F3 F 0.3 0.3 0 0 0.4
    F4 F 0.3 0.3 0 0 -0.4
  bonds: length[nm] k[kJ/mol/nm2]
    C F1 0.4 1000
    C F2 0.4 1000
    C F3 0.4 1000
    C F4 0.4 1000
"""


def _agrees(study: Study, engine: str, folder: Path) -> None:
    setup = study.setup()
    folder.mkdir(exist_ok=True)
    _md.write(translate(setup, engine), folder)
    rows = _md.compare(setup, _md._verify(setup, engine, folder, None), energies(setup))
    assert all(r.ok for r in rows), rows


# Ions


@pytest.mark.skipif(not find_spec("openmm"), reason="openmm")
@pytest.mark.parametrize("water, name", [("SPC/E", "spce"), ("TIP3P", "tip3p")])
def test_ions_agree_with_another_copy_of_the_tables(water: str, name: str) -> None:
    path = files("openmm.app") / "data" / "amber14" / f"{name}.xml"
    rows = {
        a.get("type"): a
        for a in ElementTree.fromstring(path.read_text("utf-8")).iter("Atom")
        if a.get("epsilon")
    }
    for ion in ION_MODELS:
        text = WATER.replace("SPC/E", water)
        other = "Cl-" if ion.endswith("+") else "Na+"
        text += f"molecule a: 1\n  model: {ion}\nmolecule b: 1\n  model: {other}\n"
        kind = Study.parse(BOX + text).setup().contents[1][0]
        (site,) = kind.sites
        found = rows[f"{name}_standard-{ion}"]
        assert site.sigma == pytest.approx(float(found.attrib["sigma"]), rel=1e-12)
        assert site.epsilon == pytest.approx(float(found.attrib["epsilon"]), rel=1e-12)
        assert site.charge == (1 if ion.endswith("+") else -1)
        assert water in kind.source and "10.1021/jp8001614" in kind.source


def test_every_ion_is_offered_and_has_two_sets() -> None:
    assert ION_MODELS == ("Li+", "Na+", "K+", "Rb+", "Cs+", "F-", "Cl-", "Br-", "I-")
    a, b = (
        Study.parse(BOX + WATER.replace("SPC/E", w) + SODIUM + CHLORIDE).setup()
        for w in ("SPC/E", "TIP3P")
    )
    assert a.contents[1][0].sites[0].sigma < b.contents[1][0].sites[0].sigma


def test_the_order_of_the_blocks_does_not_matter() -> None:
    first = Study.parse(BOX + SODIUM + WATER + CHLORIDE).setup()
    second = Study.parse(BOX + WATER + CHLORIDE + SODIUM).setup()
    kinds = [{k.name: k for k, _ in s.contents} for s in (first, second)]
    assert kinds[0] == kinds[1]


@pytest.mark.parametrize(
    "text, message",
    [
        (SODIUM + CHLORIDE, "one water model"),
        (WATER.replace("SPC/E", "SPC") + SODIUM + CHLORIDE, "not for SPC"),
        (
            WATER + WATER.replace("water", "w").replace("SPC/E", "TIP3P") + SODIUM,
            "SPC/E and TIP3P",
        ),
        (WATER + SODIUM.replace("Na+", "Mg2+"), "Mg2"),
        (WATER + SODIUM + "  charges: Gasteiger\n", "takes no other lines"),
    ],
)
def test_ions_without_matching_values_are_refused(text: str, message: str) -> None:
    with pytest.raises(StudyError, match=re.escape(message)):
        Study.parse(BOX + text)


@pytest.mark.parametrize("engine", ENGINES)
def test_salt_water_has_one_energy(engine: str, tmp_path: Path) -> None:
    text = BOX + "cutoff: 0.9 nm\n" + WATER.replace("SPC/E", "TIP3P") + SODIUM + CHLORIDE
    _agrees(Study.parse(text), engine, tmp_path / engine)


# The net charge


def test_a_charged_box_names_the_lines_that_are_missing() -> None:
    with pytest.raises(StudyError) as caught:
        Study.parse(BOX + WATER + SODIUM)
    text = str(caught.value)
    assert "2 e" in text and "molecule chloride: 2 / model: Cl-" in text
    lines = re.search(r"Add these lines: (molecule \w+: \d+) / (model: \S+)", text)
    assert lines is not None
    fixed = Study.parse(BOX + WATER + SODIUM + f"{lines[1]}\n  {lines[2]}\n")
    assert fixed.setup().contents[-1][1] == 2


def test_a_charged_box_changes_a_count_that_is_there() -> None:
    with pytest.raises(StudyError, match=r"Write 'molecule salt: 3' instead of 1"):
        Study.parse(
            BOX + WATER + SODIUM.replace(": 2", ": 3") + "molecule salt: 1\n  model: Cl-\n"
        )
    # A name that belongs to something else is not used twice.
    other = BALL.replace("molecule ball", "molecule sodium")
    with pytest.raises(StudyError, match="molecule added-sodium: 2 / model: Na"):
        Study.parse(BOX + WATER + CHLORIDE + other)


def test_a_charged_box_without_matching_water_says_so() -> None:
    ion = "molecule na: 1\n  atoms: element charge[e] sigma[nm] epsilon[kJ/mol]\n"
    text = WATER.replace("SPC/E", "SPC") + ion + "    Na 1 0.25 0.1\n"
    with pytest.raises(StudyError, match="charge: .* 1 e.*SPC/E or TIP3P"):
        Study.parse(BOX + text)
    with pytest.raises(StudyError, match="charge: .*0.4 e.*whole number"):
        Study.parse(BOX + WATER + ion + "    Na 0.4 0.25 0.1\n")


# Water that fills the box


def test_fill_follows_from_the_free_volume() -> None:
    text = BOX + "molecule water: fill\n  model: TIP3P\n"
    study = Study.parse(text)
    ((kind, count),) = study.setup().contents
    grams = count * kind.mass / 6.02214076e23
    assert grams / (2.4**3 * 1e-21) == pytest.approx(0.997, abs=0.001)
    assert "molecule water: fill" in study.text()
    again = Study.parse(study.text())
    assert again.text() == study.text()
    assert np.array_equal(again.setup().positions, study.setup().positions)
    report = str(study.check())
    assert f"{count} × water" in report and "0.997 g/cm3" in report


def test_fill_leaves_room_for_the_other_molecules() -> None:
    fill = "molecule water: fill\n  model: SPC/E\n"
    empty = Study.parse(BOX + fill).setup().contents[-1][1]
    many = BALL.replace("ball: 1", "ball: 20")
    counts = {
        order: dict((k.name, n) for k, n in Study.parse(BOX + order).setup().contents)[
            "water"
        ]
        for order in (many + fill, fill + many)
    }
    assert len(set(counts.values())) == 1  # The order of the blocks does not matter.
    (count,) = set(counts.values())
    assert 0.6 * empty < count < empty


@pytest.mark.parametrize(
    "text, message",
    [
        (HEAD + "density: 1 g/cm3\nmolecule w: fill\n  model: SPC/E\n", "fill"),
        (BOX + BALL.replace(": 1", ": fill", 1), "named water"),
        (BOX + "molecule w: fill\n  model: Na+\n" + WATER, "named water"),
        (
            BOX + "molecule a: fill\n  model: SPC/E\nmolecule b: fill\n  model: SPC/E\n",
            "one block",
        ),
        (
            BOX + "coordinates: x.xyz\nmolecule w: fill\n  model: SPC/E\n",
            "Write the number",
        ),
        (BOX + "molecule w: many\n  model: SPC/E\n", "whole number"),
        (
            BOX + BALL.replace(": 1", ": 900", 1) + "molecule w: fill\n  model: SPC/E\n",
            "no room",
        ),
    ],
)
def test_fill_is_refused_where_it_has_no_meaning(text: str, message: str) -> None:
    with pytest.raises(StudyError, match=message):
        Study.parse(text)


# A box from the size of the molecule


def test_padding_makes_a_cube_around_the_molecule() -> None:
    fill = "molecule water: fill\n  model: SPC/E\n"
    setup = Study.parse(HEAD + "padding: 1 nm\n" + fill + BALL).setup()
    kind = setup.contents[1][0]
    side = _pack.side_for(_pack.extent(kind.shape), 1.0)
    assert setup.box == (side, side, side)
    assert 2.7 < side < 3
    ions = "molecule na: 1\n  model: Na+\nmolecule cl: 1\n  model: Cl-\n"
    assert (
        Study.parse(HEAD + "padding: 1 nm\n" + fill + BALL + ions).setup().box == setup.box
    )


@pytest.mark.parametrize(
    "text, message",
    [
        (BALL.replace(": 1", ": 2", 1), "2 larger molecules.*Write box"),
        (WATER, "no larger molecule.*Write box"),
        (BALL + BALL.replace("ball", "other"), "ball, other"),
        (BALL + "box: 3 nm\n", "one of box, density and padding"),
    ],
)
def test_padding_needs_one_large_molecule(text: str, message: str) -> None:
    with pytest.raises(StudyError, match=message):
        Study.parse(HEAD + "padding: 1 nm\n" + text)


# Charged molecules


CHARGED = {
    "acetate": ("CC(=O)[O-]", -1),
    "ammonium": ("[NH4+]", 1),
    "methylammonium": ("C[NH3+]", 1),
    "glycine": ("[NH3+]CC(=O)[O-]", 0),
}


def _charged(name: str, water: str = "SPC/E") -> str:
    smiles, charge = CHARGED[name]
    text = f"molecule {name}: 1\n  smiles: {smiles}\n  forcefield: openff-2.2.1\n"
    text += "  charges: Gasteiger\n"
    if charge:
        ion = "Na+" if charge < 0 else "Cl-"
        text += f"molecule ion: {abs(charge)}\n  model: {ion}\n"
    return text + f"molecule water: fill\n  model: {water}\n"


@openff
@pytest.mark.parametrize("name", CHARGED)
@pytest.mark.parametrize("engine", ENGINES)
def test_charged_molecules_have_one_energy(name: str, engine: str, tmp_path: Path) -> None:
    study = Study.parse(HEAD + "padding: 0.9 nm\ncutoff: 0.8 nm\n" + _charged(name))
    assert round(study.setup().contents[0][0].charge, 6) == CHARGED[name][1]
    if name == "ammonium" and engine == "LAMMPS":
        # SHAKE holds three bonds of one atom at most. The way out is named.
        with pytest.raises(StudyError, match="openff_unconstrained-2.2.1"):
            study.translate(engine)
        return
    _agrees(study, engine, tmp_path / engine)


@openff
def test_a_charged_molecule_from_a_file(tmp_path: Path) -> None:
    Molecule = pytest.importorskip("openff.toolkit").Molecule
    molecule = Molecule.from_smiles("CC(=O)[O-]")
    molecule.generate_conformers(n_conformers=1)
    molecule.to_file(str(tmp_path / "acetate.sdf"), "sdf")
    text = HEAD + "padding: 1 nm\n" + _charged("acetate")
    text = text.replace("smiles: CC(=O)[O-]", "file: acetate.sdf")
    assert round(Study.parse(text, tmp_path).setup().contents[0][0].charge, 6) == -1


@openff
def test_a_missing_stereo_centre_is_reported() -> None:
    text = HEAD + "padding: 1 nm\n" + _charged("glycine")
    alanine = text.replace("[NH3+]CC(=O)[O-]", "[NH3+]C(C)C(=O)[O-]")
    report = Study.parse(alanine).check()
    (found,) = [f for f in report.findings if f.code == "stereo"]
    assert found.severity == "warning"
    smiles = re.search(r"smiles: (\S+@\S+)", found.fix)
    assert smiles is not None  # The isomer that was made, ready to be written.
    chosen = text.replace("[NH3+]CC(=O)[O-]", smiles[1])
    assert "stereo" not in str(Study.parse(chosen).check())
    assert "stereo" not in str(Study.parse(text).check())


def test_the_study_of_a_preparation_record_is_understood() -> None:
    """The page writes its study with compose(). Every line of it has to be a known word."""
    lines = BALL.splitlines()[1:]
    source = dict(
        database="local file",
        id="ball.sdf",
        url=None,
        fetched_at=None,
        sha256="0" * 64,
        citation=None,
        origin="given",
    )
    row = dict(count=1, charge=0, atoms=5, mass=88.0)
    found = record(
        name="ball",
        kind="molecule",
        title="A test molecule",
        source=source,
        atoms={},
        changes=[],
        options=[],
        choices={},
        problems=[],
        molecules=[dict(row, name="ball", lines=[x[2:] for x in lines])],
        extent_nm=_pack.extent(
            [(0, 0, 0), (0.4, 0, 0), (0, 0.4, 0), (0, 0, 0.4), (0, 0, -0.4)]
        ),
        files={},
        tools={},
    )
    setup = Study.parse(compose(found, Medium(salt=0.15, water="SPC/E"))).setup()
    counts = {kind.name: n for kind, n in setup.contents}
    assert (
        counts["sodium"] == counts["chloride"] == round(0.15 * 0.602214 * setup.box[0] ** 3)
    )
    assert counts["water"] > 500 and [s.name for s in setup.stages] == ["warm", "run"]


# The review


def test_check_says_which_engine_is_installed(monkeypatch: pytest.MonkeyPatch) -> None:
    from kidepolku import _discovery

    known = _discovery.engines()

    def found(present: tuple[str, ...]) -> list[str]:
        rows = tuple(
            _discovery.EngineInfo(x.name, x.name in present, x.tasks, x.requirement)
            for x in known
        )
        monkeypatch.setattr(_discovery, "engines", lambda: rows)
        report = Study.parse(BOX + WATER).check()
        assert report.ok and not [f for f in report.findings if f.severity != "ok"]
        return [f.message for f in report.findings if f.code == "engine"]

    lammps, openmm, gromacs = found(("LAMMPS", "OpenMM"))
    assert lammps.startswith("LAMMPS can express every word of this study.")
    assert "installed" in openmm and "not installed" not in openmm
    assert gromacs == "GROMACS could run this study but is not installed."


def test_a_value_without_an_error_says_how_long_to_run() -> None:
    from kidepolku.study import _advice
    from kidepolku.units import K, Quantity, fs

    def series(seed: int, count: int, memory: float) -> list[Quantity]:
        draw = np.random.default_rng(seed)
        x, rows = float(draw.normal()), []
        for noise in draw.normal(size=count):
            x = memory * x + math.sqrt(1 - memory**2) * noise
            rows.append((300 + x) * K)
        return rows

    # Memory 0.8 for each step makes one independent sample out of nine, and 200 samples
    # are too few. Forty independent ones in the kept four fifths take 9 ps.
    said = [_advice([series(i, 200, 0.8)], 20 * fs, kept=0.8) for i in range(40)]
    times = [float(m[1]) for x in said if (m := re.fullmatch(r"Run about ([\d.]+) ps", x))]
    assert len(times) > 20
    assert statistics.median(times) == pytest.approx(9, rel=0.3)
    assert _advice([series(1, 40, 0.0)], 20 * fs, kept=0.8) == (
        "Run at least 2.5 ps, which keeps 100 samples"
    )
    rising = [(300 + i) * K for i in range(400)]
    assert "cannot tell how long" in _advice([rising], 20 * fs, kept=0.8)
