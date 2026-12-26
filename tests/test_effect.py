"""The general check of native lines accepts sound physics and finds planted mistakes."""

import json
import shutil
from importlib.util import find_spec
from pathlib import Path
from typing import Any

import pytest

from kidepolku import Study
from kidepolku._effect import Effect, hollow
from kidepolku.cli import main
from kidepolku.studio._language import _open

np: Any = pytest.importorskip("numpy")
gmx = pytest.mark.skipif(not shutil.which("gmx"), reason="needs GROMACS")
lmp = pytest.mark.skipif(not shutil.which("lmp"), reason="needs LAMMPS")
omm = pytest.mark.skipif(find_spec("openmm") is None, reason="needs OpenMM")

EPSILON, SIGMA = 228 * 0.00831446261815324 / 4.184, 3.96  # xenon in kcal/mol and Å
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
"""
WATER = """\
study: simulation
molecule water: 120
  model: SPC/E
density: 0.997 g/cm3
cutoff: 0.7 nm
temperature: 300 K
minimize: 100
sample: 20 fs
stage warm: 0.2 ps
  ensemble: NVT
stage run: 0.4 ps
  ensemble: NVT
"""


def effects(text: str, folder: Path | None = None) -> list[Effect]:
    return [e for rows in Study.parse(text, folder).effects().values() for e in rows]


def lammps(*lines: str) -> str:
    return "engine: LAMMPS\nnative LAMMPS:\n" + "".join(f"  {x}\n" for x in lines)


def spring(force: float) -> str:
    return (
        "engine: OpenMM\nnative OpenMM:\n"
        '  s = mm.CustomExternalForce("0.5*k*((x-0.2)^2+(y-0.2)^2+(z-0.2)^2)")\n'
        f'  s.addGlobalParameter("k", {force})\n'
        '  s.addParticle(atoms["xe"][0], [])\n'
        "  system.addForce(s)\n"
    )


def table(folder: Path, factor: float) -> str:
    """Write Lennard-Jones as a LAMMPS table whose forces are multiplied by a factor."""
    r = np.linspace(2.5, 9.5, 2000)
    x = (SIGMA / r) ** 6
    u = 4 * EPSILON * x * (x - 1)
    f = factor * 24 * EPSILON * x * (2 * x - 1) / r
    rows = [
        f"{i} {a:.9g} {b:.12g} {c:.12g}"
        for i, (a, b, c) in enumerate(zip(r, u, f, strict=True), 1)
    ]
    head = "# xenon\n\nXE\nN 2000 R 2.5 9.5\n\n"
    (folder / "xe.table").write_text(head + "\n".join(rows) + "\n", encoding="ascii")
    return lammps("pair_style table linear 2000", "pair_coeff 1 1 xe.table XE 9.5")


@lmp
def test_the_energies_are_those_of_an_independent_sum() -> None:
    # Mie 14-6 of the same starting structure, added up here without any engine.
    text = XENON + lammps("pair_style mie/cut 9.5", f"pair_coeff 1 1 {EPSILON!r} 3.96 14 6")
    (e,) = effects(text)
    setup = Study.parse(text).setup()
    x, side = setup.positions, setup.box[0]
    d = x[:, None] - x[None]
    d -= side * np.rint(d / side)
    r = np.sqrt((d**2).sum(-1))[np.triu_indices(len(x), 1)]
    s = 0.396 / r[r < 0.95]
    c = 14 / 8 * (14 / 6) ** (6 / 8) * 228 * 0.00831446261815324
    assert e.after == pytest.approx(float((c * (s**14 - s**6)).sum()), rel=1e-9)
    lj = 4 * 228 * 0.00831446261815324 * float((s**12 - s**6).sum())
    assert e.before == pytest.approx(lj, rel=1e-9)
    assert e.verdict == "agree" and e.ok


@lmp
def test_a_wrong_unit_is_seen_at_once() -> None:
    # Epsilon in kelvin where LAMMPS expects kcal/mol.
    (e,) = effects(XENON + lammps("pair_style mie/cut 9.5", "pair_coeff 1 1 228 3.96 14 6"))
    assert e.strong and not e.ok and "kcal/mol" in str(e)


@lmp
@pytest.mark.parametrize("factor", [4.184, -1, 1.1])
def test_a_table_with_wrong_forces_is_found(tmp_path: Path, factor: float) -> None:
    (e,) = effects(XENON + table(tmp_path, factor), tmp_path)
    assert e.verdict == "disagree" and not e.ok and "WARNING" in str(e)


@lmp
def test_a_sound_table_raises_no_alarm(tmp_path: Path) -> None:
    (e,) = effects(XENON + table(tmp_path, 1), tmp_path)
    assert e.ok and "WARNING" not in str(e)


@lmp
def test_a_perfect_crystal_raises_no_alarm() -> None:
    # 216 atoms fill a cubic grid, where every force is zero by symmetry. With a cutoff of
    # 0.95 nm a whole shell of neighbours lies on the edge, and the plain energy jumps.
    grid = XENON.replace("xe: 108", "xe: 216")
    (edge,) = effects(
        grid + lammps("pair_style mie/cut 9.5", f"pair_coeff 1 1 {EPSILON!r} 3.96 14 6")
    )
    assert edge.ok
    grid = grid.replace("0.95 nm", "0.9 nm")
    mie = lammps("pair_style mie/cut 9.0", f"pair_coeff 1 1 {EPSILON!r} 3.96 14 6")
    (e,) = effects(grid + mie)
    assert (e.changed, e.verdict) == (0, "agree") and e.after != e.before


@lmp
@pytest.mark.parametrize(("reach", "verdict"), [(9.5, "agree"), (6.0, "disagree")])
def test_a_three_body_term_cut_too_early_is_found(reach: float, verdict: str) -> None:
    # Axilrod-Teller-Muto for xenon. At 6 Å a triple still carries a visible energy.
    (e,) = effects(
        XENON
        + lammps(
            f"pair_style hybrid/overlay lj/cut 9.5 atm 9.5 {reach}",
            f"pair_coeff 1 1 lj/cut {EPSILON!r} 3.96",
            "pair_coeff * * atm 1 80000",
        )
    )
    assert e.verdict == verdict


@lmp
def test_a_fix_needs_its_energy() -> None:
    lines = ("group one id 5", "fix s one spring tether 2 5 5 5 0")
    (without,) = effects(XENON + lammps(*lines))
    (counted,) = effects(XENON + lammps(*lines, "fix_modify s energy yes"))
    assert (without.verdict, counted.verdict) == ("no energy", "agree")
    assert "fix_modify" in str(without)
    assert (without.changed, without.atoms) == (1, 108)


@lmp
def test_random_forces_and_output_are_told_apart() -> None:
    (bath,) = effects(XENON + lammps("fix l all langevin 170 170 1000 77"))
    (output,) = effects(XENON + lammps("compute v all vacf"))
    assert (bath.verdict, output.verdict) == ("no energy", "nothing")


@omm
def test_openmm_forces_are_measured() -> None:
    (e,) = effects(XENON + spring(4000))
    first = Study.parse(XENON).setup().positions[0]
    assert e.after - e.before == pytest.approx(2000 * float(((first - 0.2) ** 2).sum()))
    assert (e.verdict, e.changed) == ("agree", 1)
    (nothing,) = effects(XENON + spring(0))
    (heavy,) = effects(XENON + spring(4e7))
    assert nothing.verdict == "nothing" and heavy.strong


@gmx
def test_a_field_pushes_charges_and_leaves_neutral_atoms_alone() -> None:
    field = "engine: GROMACS\nnative GROMACS:\n  electric-field-x = 0.5 0 0 0\n"
    (e,) = effects(WATER + field)
    # The force on oxygen is q E with 1 V/nm = 96.485 kJ/mol/nm/e.
    assert e.force == pytest.approx(0.8476 * 0.5 * 96.48533, rel=1e-3)
    assert (e.verdict, e.changed) == ("no energy", 360)
    assert effects(XENON + field)[0].verdict == "nothing"


@gmx
def test_native_gromacs_lines_name_the_groups_of_the_study(tmp_path: Path) -> None:
    pull = """\
engine: GROMACS
native GROMACS:
  pull = yes
  pull-ngroups = 1
  pull-ncoords = 1
  pull-group1-name = xe
  pull-coord1-type = umbrella
  pull-coord1-geometry = distance
  pull-coord1-groups = 0 1
  pull-coord1-k = 500
  pull-coord1-start = no
  pull-coord1-init = 0.4
"""
    one = WATER.replace("water: 120", "water: 119") + "molecule xe: 1\n"
    one += "  atoms: element sigma[nm] epsilon[K]\n    Xe 0.396 228\n"
    study = Study.parse(one + pull)
    (e,) = [x for rows in study.effects().values() for x in rows]
    assert (e.verdict, e.changed) == ("agree", 1)
    (run,) = study.run(output=tmp_path)
    assert "[ xe ]" in (run.directory / "index.ndx").read_text()
    # GROMACS warns of the absolute reference. The researcher asked for it and is told.
    assert any("WARNING: GROMACS warns" in n for n in run.notes)


@omm
def test_each_stage_is_measured_with_its_own_lines() -> None:
    push = """\
    f = mm.CustomExternalForce("-30*x")
    for i in atoms["water.O"]:
        f.addParticle(i, [])
    system.addForce(f)
"""
    text = WATER + "  native OpenMM:\n" + push + "engine: OpenMM\n"
    (e,) = effects(text)
    assert (e.stage, e.verdict, e.changed) == ("run", "agree", 120)


@lmp
def test_a_run_keeps_the_check_and_warns_of_empty_files(tmp_path: Path) -> None:
    lines = (
        "variable zero equal 0",
        "fix a all ave/time 10 1 10 v_zero file zero.dat",
        "fix p all addforce 5 0 0",
    )
    run = Study.parse(XENON + lammps(*lines)).run(output=tmp_path)
    (result,) = run
    notes = "\n".join(result.notes)
    assert "They add forces but no energy" in notes
    assert "WARNING: zero.dat holds nothing but zeros" in notes
    assert "the total energy changed by" in notes and "half the timestep" in notes
    shown = _open(tmp_path, run.directory.name)
    assert [e["verdict"] for e in shown["effects"]] == ["no energy"]
    record = json.loads((result.directory / "provenance.json").read_text())
    assert record["native_lines"][0]["verdict"] == "no energy" and record["warnings"]


@lmp
def test_a_check_that_fails_does_not_stop_the_run(tmp_path: Path) -> None:
    # The name of this fix is unknown to LAMMPS, so both report it.
    text = XENON + lammps("fix q all no/such/fix 1")
    with pytest.raises(RuntimeError, match="no/such/fix"):
        Study.parse(text).effects()
    with pytest.raises(RuntimeError, match="no/such/fix"):
        Study.parse(text).run(output=tmp_path)


@lmp
def test_the_command_line_tests_without_a_run(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    study = tmp_path / "x.study"
    study.write_text(XENON + lammps("fix p all addforce 5 0 0"), encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("sys.argv", ["kidepolku", "run", "x.study", "--check"])
    assert main() == 0
    assert "They add forces but no energy" in capsys.readouterr().out
    assert [p.name for p in tmp_path.iterdir()] == ["x.study"]


def test_a_study_without_native_lines_needs_no_check() -> None:
    assert Study.parse(XENON).effects() == {}


def test_empty_tables_are_named() -> None:
    assert hollow("# t v\n0 0\n10 0.0\n") == "holds nothing but zeros"
    assert hollow("@ title\n&\n") == "holds no numbers"
    assert hollow("# t v\n0 0\n10 -1e-3\n") == ""
