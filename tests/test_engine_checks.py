"""What the check of the starting energy can and cannot miss, with a small protein."""

import shutil
from dataclasses import replace
from importlib import resources
from importlib.util import find_spec
from io import StringIO
from pathlib import Path

import pytest

from kidepolku import Study, _md
from kidepolku._reference import energies, tail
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
HEAD = "study: simulation\ncutoff: 0.9 nm\ntemperature: 300 K\n"


def two_peptides(folder: Path) -> Path:
    """Write Gly-Lys-Gly twice, as two chains 1.1 nm apart with all hydrogens."""
    app = pytest.importorskip("openmm.app")
    mm = pytest.importorskip("openmm")
    data = resources.files("kidepolku").joinpath("data/GKG.pdb").read_text("ascii")
    source = app.PDBFile(StringIO(data))
    field = app.ForceField("amber14/protein.ff14SB.xml")
    both = app.Modeller(source.topology, source.positions)
    away = [p + mm.Vec3(0, 0, 1.1) * mm.unit.nanometer for p in source.positions]
    both.add(source.topology, away)
    both.addHydrogens(field, pH=7.0)
    for chain, name in zip(both.topology.chains(), "AB", strict=True):
        chain.id = name
    path = folder / "two.pdb"
    with path.open("w", encoding="ascii") as out:
        app.PDBFile.writeFile(both.topology, both.positions, out, keepIds=True)
    return path


def solution(folder: Path, water: int = 700, **words: str) -> Study:
    two_peptides(folder)
    text = (
        HEAD + "box: 3 nm\nmolecule protein: 1\n  file: two.pdb\n  forcefield: ff14SB\n"
        "molecule chloride: 2\n  atoms: element charge[e] sigma[nm] epsilon[kJ/mol]\n"
        f"    Cl -1 0.4478 0.149\nmolecule water: {water}\n  model: TIP3P\n"
        "stage hold: 0.02 ps\n  ensemble: NVE\n"
    )
    return Study.parse(text, folder, **words)


@pytest.mark.parametrize("engine", ENGINES)
def test_each_engine_counts_the_tail_as_expected(engine: str, tmp_path: Path) -> None:
    """The known difference between engines is calculated and no longer allowed for."""
    setup = solution(tmp_path).setup()
    exact = energies(setup)
    folder = tmp_path / engine
    folder.mkdir()
    _md.write(translate(setup, engine), folder)
    found = _md._verify(setup, engine, folder, None)
    rows = {c.term: c for c in _md.compare(setup, found, exact, engine)}
    assert all(c.ok for c in rows.values()), rows
    lj = rows["lennard-jones"]
    assert abs(lj.engine - lj.reference - lj.expected) < 2e-6 * abs(lj.reference) + 1e-3
    assert abs(lj.expected) < 1e-2 * abs(tail(setup))
    assert (lj.expected == 0) == (engine == "LAMMPS")
    assert all(c.expected == 0 for c in rows.values() if c.term != "lennard-jones")


@pytest.mark.parametrize("engine", ENGINES)
def test_wrong_sigma_of_one_atom_type_is_found(engine: str, tmp_path: Path) -> None:
    """The tail correction used to be the tolerance once a type had a single atom."""
    setup = solution(tmp_path).setup()
    exact = energies(setup)
    kind = setup.contents[0][0]
    # The nitrogen at the end of a lysine side chain. Its type also has another end.
    chosen = next(s for s in kind.sites if s.name == "NZ")
    sites = tuple(
        replace(s, sigma=1.02 * s.sigma) if s.name == "NZ" else s for s in kind.sites
    )
    wrong = replace(setup, contents=((replace(kind, sites=sites), 1), *setup.contents[1:]))
    assert chosen.epsilon > 0
    folder = tmp_path / engine
    folder.mkdir()
    _md.write(translate(wrong, engine), folder)
    found = _md._verify(setup, engine, folder, None)
    rows = _md.compare(setup, found, exact, engine)
    assert [c.term for c in rows if not c.ok] == ["lennard-jones"]
    assert "lennard-jones" in [c.term for c in _md.compare(setup, found, exact) if not c.ok]


@pytest.mark.parametrize("engine", ENGINES)
def test_a_box_without_a_reference_still_gives_a_result(
    engine: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """OpenMM ran to the end and then missed the file that only the check writes."""
    monkeypatch.setattr(_md, "MAX_ATOMS", 100)
    text = (
        HEAD + "molecule ar: 180\n  atoms: element sigma[nm] epsilon[K]\n"
        "    Ar 0.3405 119.8\nbox: 2.4 nm\nminimize: 10\ntime: 0.08 ps\nensemble: NVT\n"
    )
    run = Study.parse(text, engine=engine).run(output=tmp_path)
    assert not run.failures
    assert any("NOT verified" in note for note in run[0].notes)
