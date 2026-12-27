"""Shape of the large molecule of a run, and the start file for viewers."""

import csv
import math
from dataclasses import replace
from pathlib import Path
from typing import Any

import pytest
from test_reference_energy import box_of, pair_of_chains

from kidepolku import Study, _md
from kidepolku._build import _water
from kidepolku._setup import Setup, Site, Species
from kidepolku._solute import hybrid36, rotation, solute, start_pdb

np = pytest.importorskip("numpy")
WATER = _water("water", "TIP3P")
BOX = (3.0, 3.2, 3.4)


def turn(seed: int) -> Any:
    """Return a random proper rotation."""
    q = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))[0]
    return q * np.sign(np.linalg.det(q))


def protein(residues: int = 6) -> Species:
    """Return a helix of residues with three atoms, in chain A from residue 9."""
    sites: list[Site] = []
    shape: list[tuple[float, float, float]] = []
    for i in range(residues):
        for j, (name, element, mass) in enumerate(
            (("N", "N", 14.0), ("CA", "C", 12.0), ("HA", "H", 1.0))
        ):
            number = "9A" if i == 1 else str(9 + i - (i > 0))
            sites.append(Site(name, element, mass, 0.0, 0.3, 0.4, f"A:{number}:ALA"))
            angle = 1.7 * i + 0.4 * j
            shape.append(
                (0.23 * math.cos(angle), 0.23 * math.sin(angle), 0.15 * i + 0.05 * j)
            )
    bonds = tuple((i, i + 1, 0.15, 1000.0) for i in range(len(sites) - 1))
    return Species("protein", tuple(sites), tuple(shape), bonds, assembly=True)


def world(kinds: list[tuple[Species, int]]) -> Setup:
    x = np.concatenate([np.array(k.shape) + 1.5 for k, n in kinds for _ in range(n)])
    return box_of(kinds, BOX, x, pme=False)


# Whole molecules


def test_every_chain_becomes_whole_beside_its_partner() -> None:
    """The loop over bonds never reached a chain that has no bond to the first one."""
    kind = pair_of_chains()
    setup = world([(kind, 3), (WATER, 1)])
    box, shape = np.array(BOX), np.array(kind.shape)
    copies = [shape @ turn(m) + [2.9, 0.1 * m, 3.3] for m in range(3)]
    # Each chain was also moved to another image as a whole, as engines do.
    for m, copy in enumerate(copies):
        copy[5:] += box * [m - 1, 1, -m]
    water = np.array(WATER.shape) + [2.99, 0, 0]
    cut = np.concatenate([*copies, water]) % box
    x = _md._whole(np, setup, box, cut)
    for m in range(3):
        now = x[10 * m : 10 * m + 10]
        gap = now - now.mean(0)
        assert gap @ rotation(np, gap, shape - shape.mean(0)) == pytest.approx(
            shape - shape.mean(0), abs=1e-9
        )
    assert np.linalg.norm(x[31] - x[30]) == pytest.approx(0.09572)
    assert ((x[30:].mean(0) >= 0) & (x[30:].mean(0) < box)).all()


# The radial distribution


def test_a_name_selects_every_atom_that_has_it() -> None:
    setup = world([(WATER, 2), (protein(6), 1)])
    (alpha, oxygen), owners = _md._histogram(np, setup, ("protein.CA", "water.O"))
    assert alpha.tolist() == [6 + 3 * i + 1 for i in range(6)]
    assert oxygen.tolist() == [0, 3]
    assert owners.tolist() == [0] * 3 + [1] * 3 + [2] * 18
    with pytest.raises(ValueError, match="only one molecule"):
        _md._histogram(np, setup, ("protein.CA", "protein.N"))


# Shape


def test_shape_ignores_motion_of_the_whole_and_sees_a_mirror() -> None:
    kind = protein()
    setup = world([(WATER, 2), (kind, 1)])
    chosen = solute(setup)
    assert chosen and chosen.label == "C-alpha" and len(chosen.atoms) == 6
    shape = np.array(kind.shape)
    mass = np.array([s.mass for s in kind.sites])
    centre = (mass[:, None] * shape).sum(0) / mass.sum()
    radius = math.sqrt(float((mass * ((shape - centre) ** 2).sum(1)).sum() / mass.sum()))
    before = setup.positions.copy()
    before[6:] = shape @ turn(5) + [0.3, -2, 7]
    rmsd, gyration = chosen.measure(np, before)
    assert rmsd == pytest.approx(0, abs=1e-9)
    assert gyration == pytest.approx(radius, rel=1e-12)
    before[6:] = shape * [1, 1, -1]
    assert chosen.measure(np, before)[0] > 0.05  # A mirror image is another molecule.
    # One of the six alpha carbons moves by 0.06 nm along a line through all others.
    line = replace(kind, shape=tuple((0.0, 0.0, 0.1 * i) for i in range(18)))
    setup = world([(line, 1)])
    moved = np.array(line.shape)
    moved[1::3, 2] *= 1.1
    found = solute(setup)
    assert found
    wanted = 0.1 * np.std(np.array(line.shape)[1::3, 2])
    assert found.measure(np, moved)[0] == pytest.approx(wanted, rel=1e-9)


def test_only_a_large_molecule_is_followed() -> None:
    beads = tuple(Site(f"C{i}", "C", 12.0, 0.0, 0.34, 0.4) for i in range(21))
    shape = tuple((0.1 * i, 0.0, 0.0) for i in range(21))
    big = Species("big", beads, shape)
    small = Species("small", beads[:20], shape[:20])
    assert solute(world([(WATER, 9), (small, 1)])) is None
    assert solute(world([(big, 2)])) is None  # No single shape to follow.
    one = solute(world([(WATER, 9), (big, 1), (small, 1)]))
    assert one and one.kind is big and one.first == 27 and one.label == "heavy atoms"
    first = solute(world([(big, 1), (protein(), 2)]))
    assert first and first.kind.name == "protein" and first.copies == 2


# The file for viewers


def test_hybrid_36() -> None:
    assert [hybrid36(n, 4) for n in (1, 9999, 10000, 10035, 10036)] == [
        "   1", "9999", "A000", "A00Z", "A010",
    ]  # fmt: skip
    assert hybrid36(99999, 5) == "99999" and hybrid36(100000, 5) == "A0000"
    assert hybrid36(10000 + 26 * 36**3, 4) == "a000"
    with pytest.raises(ValueError, match="Too many"):
        hybrid36(10000 + 52 * 36**3, 4)


def test_start_file_names_chains_residues_and_water() -> None:
    chloride = Species("chloride", (Site("Cl", "Cl", 35.45, 0.0, 0.44, 0.1),), ((0, 0, 0),))
    setup = world([(protein(3), 1), (chloride, 1), (WATER, 2)])
    lines = start_pdb(setup).splitlines()
    atoms = [x for x in lines if x.startswith(("ATOM", "HETATM"))]
    assert len(atoms) == setup.atoms
    assert all(len(x) == 78 for x in atoms)
    assert "CRYST1   30.000   32.000   34.000  90.00  90.00  90.00 P 1           1" in lines
    assert atoms[1][:27] == "ATOM      2  CA  ALA A   9 " and atoms[1][76:78] == " C"
    assert atoms[4][:27] == "ATOM      5  CA  ALA A   9A"
    assert atoms[9][12:26] == "Cl    CL     1" and atoms[9].startswith("HETATM")
    assert atoms[10][12:26] == " O   HOH     2"
    x = [[float(line[a : a + 8]) for a in (30, 38, 46)] for line in atoms]
    assert np.array(x) == pytest.approx(10 * setup.positions, abs=6e-4)
    assert lines.index("TER") == lines.index(atoms[8]) + 1 and lines[-1] == "END"


# In a run


TEXT = """\
study: simulation
box: 2.6 nm
cutoff: 0.9 nm
temperature: 200 K
timestep: 1 fs
sample: 10 fs
frames: 4
minimize: 20
pairs14: 0.5 0.5
molecule chain: 1
  atoms: name element sigma[nm] epsilon[kJ/mol] x[nm] y[nm] z[nm]
ATOMS
  bonds: length[nm] k[kJ/mol/nm2]
BONDS
molecule ar: 60
  atoms: element sigma[nm] epsilon[K]
    Ar 0.3405 119.8
stage a: 0.04 ps
  ensemble: NVT
stage b: 0.08 ps
  ensemble: NVE
"""


def long_chain() -> str:
    rows = [
        f"    C{i} C 0.37 0.5 {0.12 * (i % 6):.3f} {0.4 * (i // 6)} 0" for i in range(22)
    ]
    x = [[float(v) for v in row.split()[4:]] for row in rows]
    bonds = [f"    C{i} C{i + 1} {math.dist(x[i], x[i + 1]):.6f} 50000" for i in range(21)]
    return TEXT.replace("ATOMS", "\n".join(rows)).replace("BONDS", "\n".join(bonds))


def test_run_writes_shape_and_start(tmp_path: Path) -> None:
    pytest.importorskip("openmm")
    study = Study.parse(long_chain(), engine="OpenMM")
    run = study.run(output=tmp_path)
    folder = run[0].directory
    with (folder / "solute.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert list(rows[0]) == ["stage", "step", "time_ps", "rmsd_nm", "gyration_nm"]
    heads = [
        x for x in (folder / "trajectory.xyz").read_text().splitlines() if "stage=" in x
    ]
    assert [f"stage={r['stage']} step={r['step']}" for r in rows] == [
        x.partition(" pbc=")[2].split(" ", 3)[3].rpartition(" ")[0] for x in heads
    ]
    assert all(0 < float(r["rmsd_nm"]) < 0.3 < float(r["gyration_nm"]) < 1 for r in rows)
    assert (folder / "start.pdb").read_text() == start_pdb(study.setup())


def test_large_trajectory_keeps_the_solute_only(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    pytest.importorskip("openmm")
    monkeypatch.setattr(_md, "LARGEST_TRAJECTORY", 5000)
    run = Study.parse(long_chain(), engine="OpenMM").run(output=tmp_path)
    folder = run[0].directory
    assert not (folder / "trajectory.xyz").exists()
    lines = (folder / "solute.xyz").read_text().splitlines()
    assert lines[0] == "22" and len(lines) % 24 == 0
    assert any("solute.xyz" in note and "WARNING" in note for note in run[0].notes)
