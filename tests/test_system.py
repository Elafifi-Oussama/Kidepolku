import hashlib
from pathlib import Path

import pytest

from kidepolku.molecule import Atom, Bond, Molecule
from kidepolku.system import Box, System
from kidepolku.units import UnitError, angstrom, e, fs, nm

WATER = Path(__file__).parents[1] / "examples/water.xyz"


def test_xyz() -> None:
    water = Molecule.from_file(WATER)
    assert water.atoms[1].position[0] == 0.1 * nm
    assert Molecule.from_file(WATER, unit=nm).atoms[1].position[0] == 1 * nm
    assert water.source_sha256 == hashlib.sha256(WATER.read_bytes()).hexdigest()
    assert System([water], Box.cubic(2 * nm)).inspect().total_charge is None
    charged = water.with_charges([-0.8 * e, 0.4 * e, 0.4 * e])
    assert charged.atoms[0].charge == -0.8 * e
    assert water.atoms[0].charge is None
    with pytest.raises(ValueError, match="one charge"):
        water.with_charges([])
    with pytest.raises(UnitError, match="XYZ coordinate"):
        Molecule.from_file(WATER, unit=fs)


@pytest.mark.parametrize(
    "data",
    [
        "",
        "0\ncomment",
        "two\n",
        "2\n\nH 0 0 0",
        "1\n\nO 0 1 2\n2",
        "1\n\nH 0 0",
        "1\n\nH 0 1 2 3",
        "1\n\nO inf 0 0",
        "1\n\nO 0 ? 1",
        "1\n\nH1 1 2 3",
    ],
)
def test_invalid_xyz(data: str, tmp_path: Path) -> None:
    path = tmp_path / "input.xyz"
    path.write_text(data)
    with pytest.raises(ValueError, match="XYZ"):
        Molecule.from_file(path)


def test_water_grid() -> None:
    system = System([Molecule.water()] * 1000, Box.cubic(3.1 * nm))
    info = system.inspect()
    assert (info.atoms, info.molecules) == (3000, 1000)
    assert info.volume.value == pytest.approx(29.791)
    assert info.density.to(nm**-3).value == pytest.approx(33.567, abs=0.005)
    assert info.total_charge == 0 * e
    assert system.first_overlap() is not None
    assert system.on_grid((10, 10, 10)).first_overlap() is None
    with pytest.raises(ValueError, match="grid"):
        system.on_grid((1, 2, 3))


def test_periodic_neighbors() -> None:
    mol = Molecule([Atom("Na", (x * nm, 0 * nm, 0 * nm), 1 * e) for x in (-0.02, 2.01)])
    system = System([mol], Box.orthorhombic(1 * nm, 20 * angstrom, 3 * nm))
    assert system.inspect().total_charge == 2 * e
    assert system.box.volume == 6 * nm**3
    hit = system.first_overlap()
    assert hit and (hit.i, hit.j) == (0, 1)
    assert hit.distance.value == pytest.approx(0.03)
    assert system.first_overlap(0.2 * angstrom) is None
    assert system.first_overlap(4 * nm)
    with pytest.raises(ValueError, match="positive"):
        system.first_overlap(0 * nm)


def test_bad_structure() -> None:
    with pytest.raises(ValueError, match="three"):
        Atom("O", [0 * nm, 1 * nm])
    with pytest.raises(UnitError, match="coordinate z"):
        Atom("O", [0 * nm, 1 * nm, 0 * fs])
    with pytest.raises(UnitError, match="charge"):
        Atom("K", [0 * nm] * 3, 1 * nm)
    with pytest.raises(ValueError, match="positive"):
        Box.cubic(0 * nm)
    with pytest.raises(UnitError, match="Box x"):
        Box.cubic(1 * fs)
    with pytest.raises(ValueError):
        Bond(0, 0)
    with pytest.raises(ValueError):
        Molecule([Atom("H", [0 * nm] * 3)], [Bond(0, 1)])
    with pytest.raises(ValueError):
        System([], Box.cubic(1 * nm))


def test_strict_distance_cutoff() -> None:
    mol = Molecule([Atom("He", (x * nm, 0 * nm, 0 * nm)) for x in (0.20, 0.25)])
    system = System([mol], Box.cubic(1 * nm))
    assert system.first_overlap(0.05 * nm) is None
    assert system.first_overlap(0.050001 * nm) is not None


def test_neighbor_search_against_all_pairs() -> None:
    import itertools
    import math
    import random

    rng = random.Random(42)
    lengths = (0.6, 1.0, 1.5)
    box = Box.orthorhombic(0.6 * nm, 1 * nm, 1.5 * nm)
    for count in (2, 7, 30):
        for _ in range(10):
            points = [[rng.uniform(-1, 2) for axis in lengths] for i in range(count)]
            mol = Molecule([Atom("Ne", [v * nm for v in point]) for point in points])
            system = System([mol], box)
            closest = min(
                math.sqrt(
                    sum(
                        (a - b - round((a - b) / side) * side) ** 2
                        for a, b, side in zip(first, second, lengths, strict=True)
                    )
                )
                for first, second in itertools.combinations(points, 2)
            )
            assert system.first_overlap(closest * 0.999 * nm) is None
            assert system.first_overlap(closest * 1.001 * nm) is not None
