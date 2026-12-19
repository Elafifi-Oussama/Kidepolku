from pathlib import Path

import pytest

from kidepolku import Atom, Box, K, Pa, System, check_observables, kJ_per_mol, nm, ps
from kidepolku.lammps.parse import parse_dump, parse_thermo
from kidepolku.lammps.real import per_cell

FIXTURES = Path(__file__).parent / "fixtures" / "lammps"


def test_real_thermo() -> None:
    rows = parse_thermo(FIXTURES / "log.lammps")
    assert [r.step for r in rows] == [0, 1, 2]
    first = rows[0]
    assert first.temperature == 85 * K
    assert first.pressure.to(Pa).value == pytest.approx(-0.01087642256538609 * 101325)
    assert first.potential_energy.to(kJ_per_mol).value == pytest.approx(
        -0.2205654691901509 * 4.184
    )
    assert first.kinetic_energy.to(kJ_per_mol).value == pytest.approx(0.25336885425 * 4.184)
    for r in rows:
        assert r.total_energy.value == pytest.approx(
            (r.potential_energy + r.kinetic_energy).value
        )


def test_real_dump() -> None:
    frames = parse_dump(FIXTURES / "trajectory.dump", units="real")
    assert [f.step for f in frames] == [0, 1, 2]
    a = frames[0]
    assert a.bounds == ((0 * nm, 3 * nm),) * 3
    assert a.positions[1] == (1.4 * nm, 1.5 * nm, 1.5 * nm)
    assert a.velocities and a.velocities[0][0].to(nm / ps).value == pytest.approx(
        -0.03500040620347688
    )
    assert a.forces and a.forces[0][0].to(kJ_per_mol / nm).value == pytest.approx(
        0.1298965118282714 * 41.84
    )
    system = System.from_atoms([Atom("Ar")] * 2, Box.cubic(3 * nm))
    assert check_observables(
        system, velocities=a.velocities, forces=[[per_cell(q) for q in v] for v in a.forces]
    ).ok


def test_positions_only_unsorted(tmp_path: Path) -> None:
    lines = (FIXTURES / "trajectory.dump").read_text().splitlines()[:11]
    lines[8] = "ITEM: ATOMS id x y z"
    lines[9:] = ["2 14 15 15", "1 10 15 15"]
    path = tmp_path / "traj"
    path.write_text("\n".join(lines))
    frame = parse_dump(path, units="real")[0]
    assert frame.positions[0][0] == 1 * nm
    assert frame.forces is None and frame.velocities is None


@pytest.mark.parametrize(
    "old,new",
    [
        ("units real", "units metal"),
        ("norm no", "norm yes"),
        ("Loop time", "Bad"),
        (" 85 ", " nan "),
        ("PotEng", "Total"),
        ("1  84", "0  84"),
    ],
)
def test_bad_log(tmp_path: Path, old: str, new: str) -> None:
    path = tmp_path / "log"
    path.write_text((FIXTURES / "log.lammps").read_text().replace(old, new))
    with pytest.raises(ValueError):
        parse_thermo(path)


@pytest.mark.parametrize(
    "old,new",
    [
        ("2 14 15", "1 14 15"),
        ("pp pp", "ff ff"),
        ("x y z", "xs ys zs"),
        ("vx vy vz", "vx vy"),
        ("10 15 15", "nan 15 15"),
    ],
)
def test_bad_dump(tmp_path: Path, old: str, new: str) -> None:
    path = tmp_path / "dump"
    path.write_text((FIXTURES / "trajectory.dump").read_text().replace(old, new))
    with pytest.raises(ValueError):
        parse_dump(path, units="real")
    path.write_text("ITEM: TIMESTEP\n0\n")
    with pytest.raises(ValueError, match="Truncated"):
        parse_dump(path, units="real")


def test_inconsistent_total(tmp_path: Path) -> None:
    path = tmp_path / "log"
    path.write_text(
        (FIXTURES / "log.lammps").read_text().replace("0.03280338505984906", "1.5")
    )
    with pytest.raises(ValueError, match="total energy"):
        parse_thermo(path)
