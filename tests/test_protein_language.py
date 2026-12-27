"""Prepared proteins in the study language keep chains, residues and energies."""

import json
import re
import shutil
import subprocess
import time
from pathlib import Path

import pytest

from kidepolku import Study, StudyError, _md
from kidepolku._reference import energies
from kidepolku._setup import Setup
from kidepolku._translate import groups_of, translate

np = pytest.importorskip("numpy")
pytest.importorskip("openmm")
DATA = Path(__file__).parent / "fixtures" / "language"
FOUND = {
    "LAMMPS": bool(shutil.which("lmp")),
    "OpenMM": True,
    "GROMACS": bool(shutil.which("gmx")),
}
ENGINES = [
    pytest.param(name, marks=pytest.mark.skipif(not found, reason=f"{name} is missing"))
    for name, found in FOUND.items()
]
HEAD = "study: simulation\nensemble: NVE\ntemperature: 300 K\ntime: 0.02 ps\nminimize: 0\n"
TWO = (
    HEAD + "box: 3 nm\ncutoff: 0.9 nm\n"
    "molecule protein: 1\n  file: two_chains.pdb\n  forcefield: ff14SB\n"
    "molecule chloride: 1\n  model: Cl-\nmolecule water: 4\n  model: TIP3P\n"
)
CRAMBIN = (
    HEAD + "padding: 1 nm\nmolecule protein: 1\n  file: crambin.pdb\n  forcefield: ff14SB\n"
)


@pytest.fixture(scope="module")
def two() -> Setup:
    return Study.parse(TWO, DATA).setup()


@pytest.fixture(scope="module")
def crambin() -> Study:
    return Study.parse(CRAMBIN, DATA)


def test_chains_stay_in_one_assembly(two: Setup) -> None:
    kind = two.contents[0][0]
    assert kind.assembly and len(kind.groups()) == 2
    assert {s.residue.split(":")[0] for s in kind.sites} == {"A", "B"}
    assert kind.scales == (0.5, 0.8333333333)


def test_check_describes_the_protein(crambin: Study) -> None:
    report = str(crambin.check())
    (line,) = [x for x in report.splitlines() if x.startswith("[OK] protein:")]
    assert "1 chain (A), 46 residues, 3 disulfide bonds, charge +0 e" in line
    assert "crambin.pdb" in report and "ff14SB" in report
    report = str(Study.parse(TWO, DATA).check())
    assert "2 chains (A, B), 6 residues, no disulfide bond, charge +1 e" in report


def test_check_names_the_doubts_about_a_protein(crambin: Study) -> None:
    def codes(study: Study) -> dict[str, str]:
        return {f.code: f.message for f in study.check().findings if f.severity != "ok"}

    found = codes(crambin)
    assert "0.02 ps" in found["protein.time"] and "no result" in found["protein.time"]
    long = Study.parse(CRAMBIN, DATA, time="1000 ps")
    assert "protein.time" not in codes(long)
    assert "protein.water" not in codes(Study.parse(TWO, DATA))
    other = codes(Study.parse(TWO.replace("TIP3P", "SPC/E"), DATA))
    assert "TIP3P" in other["protein.water"] and "SPC/E" in other["protein.water"]


@pytest.mark.parametrize("engine", ENGINES)
def test_two_chains_have_one_energy(two: Setup, engine: str, tmp_path: Path) -> None:
    _md.write(translate(two, engine), tmp_path)
    rows = _md.compare(two, _md._verify(two, engine, tmp_path, None), energies(two))
    assert all(r.ok for r in rows), rows


def test_native_files_name_the_residues(two: Setup) -> None:
    files = translate(two, "GROMACS").files
    top, gro = files["system.top"], files["system.gro"].splitlines()
    atoms = re.search(r"\[ atoms \]\n(.*?)\n\[", top, re.S)
    assert atoms is not None
    rows = [r.split() for r in atoms[1].splitlines()]
    assert rows[0][2:5] == ["1", "GLY", "N"] and rows[12][3] == "LYS"
    assert gro[2][:15] == "    1GLY      N"
    # The second chain begins again at one, which GROMACS reads as a new residue.
    names = [(r[:5].strip(), r[5:10].strip()) for r in gro[2 : 2 + len(rows)]]
    assert names == [(r[2], r[3]) for r in rows]
    # Ions and water keep the names of earlier versions.
    assert gro[2 + len(rows)][5:15] == "M2      Cl"
    data = translate(two, "LAMMPS").files["system.data"]
    marked = [x for x in data.splitlines() if x.endswith("# A:2:LYS CA")]
    assert len(marked) == 1
    model = json.loads(translate(two, "OpenMM").files["model.json"])
    protein, ion, _ = model["molecules"]
    assert protein["sites"][0]["residue"] == "A:1:GLY"
    assert "residue" not in ion["sites"][0]


def test_insertion_codes_reach_gromacs(two: Setup) -> None:
    from dataclasses import replace

    kind, *rest = two.contents
    sites = tuple(
        replace(s, residue=s.residue.replace("A:2:", "A:1A:")) for s in kind[0].sites
    )
    setup = replace(two, contents=((replace(kind[0], sites=sites), 1), *rest))
    files = translate(setup, "GROMACS").files
    assert " 1A LYS CA " in files["system.top"]
    assert "    1LYS     CA" in files["system.gro"]


def test_groups_have_one_name_for_each_atom_name(two: Setup) -> None:
    groups = groups_of(two)
    kind = two.contents[0][0]
    assert len(groups["protein_CA"]) == 6 and len(groups["protein_backbone"]) == 18
    names = [kind.sites[i].name for i in groups["protein_backbone"]]
    assert set(names) == {"N", "CA", "C"}
    distinct = len({s.name for s in kind.sites})
    # System, the three molecules, the backbone, Cl and the three atoms of water.
    assert len(groups) == 1 + 3 + distinct + 1 + 1 + 3


@pytest.mark.parametrize(
    "change, message",
    [
        (("  forcefield: ff14SB\n", ""), "needs forcefield: ff14SB"),
        (("ff14SB", "openff-2.2.1"), "ff14SB"),
        (("ff14SB\n", "ff14SB\n  charges: Gasteiger\n"), "come from ff14SB"),
        (("two_chains.pdb", "missing.pdb"), "missing.pdb"),
    ],
)
def test_mistakes_are_explained(change: tuple[str, str], message: str) -> None:
    with pytest.raises(StudyError, match=message):
        Study.parse(TWO.replace(*change), DATA)


def test_an_unprepared_file_is_refused(tmp_path: Path) -> None:
    text = (DATA / "two_chains.pdb").read_text(encoding="ascii")
    rows = [r for r in text.splitlines() if r[12:16].strip() != "HA2"]
    (tmp_path / "two_chains.pdb").write_text("\n".join(rows) + "\n", encoding="ascii")
    with pytest.raises(StudyError, match="Prepare it first"):
        Study.parse(TWO, tmp_path)


def test_a_gap_in_a_chain_is_not_closed_by_a_bond(tmp_path: Path) -> None:
    text = (DATA / "two_chains.pdb").read_text(encoding="ascii")
    # Without its end the first chain runs into the second one, one nanometre away.
    rows = [r for r in text.splitlines() if not r.startswith("TER")]
    rows = [r for r in rows if not (r[17:22] == "GLY A" and r[12:16].strip() == "OXT")]
    rows = [
        r for r in rows if not (r[17:26] == "GLY B   1" and r[12:16] in (" H2 ", " H3 "))
    ]
    rows = [
        r[:21] + f"A{int(r[22:26]) + 3:4d}" + r[26:] if r[21:22] == "B" else r for r in rows
    ]
    (tmp_path / "two_chains.pdb").write_text("\n".join(rows) + "\n", encoding="ascii")
    with pytest.raises(StudyError, match=r"A:3:GLY C and A:4:GLY N.*missing"):
        Study.parse(TWO.replace("TIP3P", "SPC/E"), tmp_path)


def test_a_protein_box_is_read_quickly(crambin: Study) -> None:
    """The constraints of a protein once took a matrix over all of its atoms."""
    from kidepolku._build import _velocities

    began = time.perf_counter()
    v = _velocities(np, crambin.setup())
    assert time.perf_counter() - began < 1.5
    kind = crambin.setup().contents[0][0]
    x = crambin.setup().positions
    along = [abs(np.dot(x[i] - x[j], v[i] - v[j])) for i, j, _ in kind.constraints()]
    assert max(along) < 1e-12


@pytest.mark.skipif(not FOUND["GROMACS"], reason="gmx")
def test_gromacs_tools_know_the_protein(crambin: Study, tmp_path: Path) -> None:
    """Hydrogen bonds, secondary structure and surface need real residues."""
    run = Study.parse(
        CRAMBIN + "stage run: 0.1 ps\n  ensemble: NVT\n"
        "tool rms:\n  groups: protein_backbone protein_backbone\n"
        "tool gyrate: -sel protein_CA\n"
        "tool sasa: -surface protein\n"
        "tool hbond: -r protein -t protein\n"
        "tool dssp:\n",
        DATA,
        engine="GROMACS",
        time="",
        ensemble="NVT",
        frames="2",
        timestep="1 fs",
        minimize="50",
    ).run(output=tmp_path)
    assert not run.failures, run.failures
    notes = "\n".join(run[0].notes)
    assert "FAILED" not in notes, notes
    home = run[0].directory / "tools"
    dssp = next(p for p in home.glob("*-dssp/*.dat")).read_text()
    assert "H" in dssp.splitlines()[0]  # Crambin has two helices.
    assert subprocess.run(["gmx", "--version"], capture_output=True).returncode == 0
