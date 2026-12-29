"""Words that repeat a published fluid simulation, and the interface for other programs."""

import io
import json
import math
import random
import shutil
import sys
from pathlib import Path

import pytest

from kidepolku import _api, _fluid
from kidepolku._electrons import basis_set
from kidepolku.cli import main
from kidepolku.study import Study, StudyError

OWN = """study: fluid
substance: own
sigma: 0.3405 nm
epsilon: 0.9960 kJ/mol
mass: 39.948 g/mol
cutoff: 0.9 nm
atoms: 216
density: 1.35 g/cm3
ensemble: NVT
temperature: 85 K
timestep: 2 fs
time: 1 ps
equilibrate: 0.2 ps
engine: LAMMPS
"""
needs_lammps = pytest.mark.skipif(not shutil.which("lmp"), reason="LAMMPS is missing")


def line(study: Study, word: str) -> str:
    deck = study.translate("LAMMPS").files["in.lammps"]
    return next(row for row in deck.splitlines() if row.startswith(word))


def test_own_numbers_reach_the_engine() -> None:
    study = Study.parse(OWN)
    _, _, _, epsilon, sigma = line(study, "pair_coeff").split()
    assert float(epsilon) == pytest.approx(0.9960 / 4.184)
    assert float(sigma) == pytest.approx(3.405)
    assert line(study, "pair_style") == "pair_style lj/cut 9"
    assert study.check().ok


@pytest.mark.parametrize(
    ("old", "new", "word"),
    [
        ("sigma: 0.3405 nm\n", "", "sigma"),
        ("substance: own", "substance: argon", "own"),
        ("cutoff: 0.9 nm", "cutoff: 0.9", "cutoff"),
        ("temperature: 85 K", "temperature: 85 K\nquantum: Feynman-Hibbs 4", "quantum"),
        ("engine: LAMMPS", "engine: GROMACS\nquantum: Feynman-Hibbs 2", "LAMMPS only"),
        (
            "ensemble: NVT",
            "ensemble: NPT\npressure: 1 bar\nmeasure: diffusion",
            "fixed box",
        ),
    ],
)
def test_wrong_words_are_named(old: str, new: str, word: str) -> None:
    assert old in OWN
    with pytest.raises(StudyError, match=word):
        Study.parse(OWN.replace(old, new)).translate("LAMMPS")


def test_feynman_hibbs_changes_the_table_as_the_formula_says() -> None:
    study = Study.parse(OWN, quantum="Feynman-Hibbs 2")
    files = study.translate("LAMMPS").files
    assert line(study, "pair_style").startswith("pair_style table linear")
    name = line(study, "pair_coeff").split()[3]
    rows = [r.split() for r in files[name].splitlines() if r[:1].isdigit()]
    r, energy = min(
        ((float(x[1]), float(x[2])) for x in rows), key=lambda x: abs(x[0] - 3.8)
    )
    e, s = 0.9960 / 4.184, 3.405
    # hbar^2 / (24 mu k T) in square angstrom, with the reduced mass of the pair
    hbar, k, u = 1.054571817e-34, 1.380649e-23, 1.66053906660e-27
    width = hbar**2 / (24 * 39.948 / 2 * u * k * 85) * 1e20

    def lj(x: float) -> float:
        return 4 * e * ((s / x) ** 12 - (s / x) ** 6)

    def quantum(x: float, h: float = 1e-3) -> float:
        first = (lj(x + h) - lj(x - h)) / (2 * h)
        second = (lj(x + h) - 2 * lj(x) + lj(x - h)) / h**2
        return width * (second + 2 * first / x)

    exact = lj(r) + quantum(r) - lj(9) - quantum(9)
    assert energy == pytest.approx(exact, abs=2e-6)
    assert abs(quantum(r)) > 1e-4  # the test can see the term


def test_neon_is_the_published_table_at_one_temperature() -> None:
    text = OWN
    for word in ("sigma", "epsilon", "mass", "cutoff"):
        text = "\n".join(x for x in text.splitlines() if not x.startswith(word))
    text = text.replace("substance: own", "substance: neon").replace("85 K", "30.26 K")
    study = Study.parse(text.replace("1.35 g/cm3", "1.2 g/cm3"), atoms="1372")
    made = study.translate("LAMMPS")
    assert study.words["quantum"] == "Feynman-Hibbs 2"
    assert any("R 0.900000000000 15.000000000000" in f for f in made.files.values())
    with pytest.raises(StudyError):
        Study.parse(study.text(), temperature="40 K").translate("LAMMPS")


def test_diffusion_of_a_random_walk(tmp_path: Path) -> None:
    rng, side, step_nm, count = random.Random(3), 20.0, 0.04, 60
    place = [[rng.uniform(0, side) for _ in range(3)] for _ in range(count)]
    with (tmp_path / "t.xyz").open("w") as out:
        for k in range(600):
            box = f"{side} 0 0 0 {side} 0 0 0 {side}"
            out.write(f'{count}\nLattice="{box}" step={k * 10} time_ps={k * 0.5}\n')
            for p in place:
                p[:] = [x + rng.gauss(0, step_nm * 10) + 0.05 for x in p]  # with a drift
                out.write("X " + " ".join(f"{x % side:.6f}" for x in p) + "\n")
    mean, error, (low, high) = _fluid.diffusion(tmp_path / "t.xyz", 1000)
    exact = step_nm**2 / (2 * 0.5) * (1 - 1 / count)
    assert abs(mean - exact) < 4 * error and error < 0.1 * exact
    assert (low, high) == pytest.approx((5, 25))
    with pytest.raises(ValueError, match="saved frames"):
        _fluid.diffusion(tmp_path / "t.xyz", 5500)
    # The same path in a box so small that the nearest image can be the wrong one.
    text = (tmp_path / "t.xyz").read_text().replace(str(side), "2.0")
    (tmp_path / "small.xyz").write_text(text)
    with pytest.raises(ValueError, match="too far"):
        _fluid.diffusion(tmp_path / "small.xyz", 1000)


def test_the_basis_with_diffuse_functions_on_hydrogen() -> None:
    name, plain, _ = basis_set("6-311+G(d,p)", None)
    more, diffuse, spherical = basis_set("6-311++G(d,p)", None)
    assert (name, more, spherical) == ("6-311+G**", "6-311++G**", True)
    assert diffuse["C"] == plain["C"]
    extra = [s for s in diffuse["H"] if s not in plain["H"]]
    assert [(s.letters, s.exponents) for s in extra] == [("S", (0.036,))]


def test_the_interface_answers_and_explains() -> None:
    about = _api.answer({"api": 1, "do": "about"})
    assert about["program"] == "Kidepolku" and "sigma" in about["words"]
    good = _api.answer(
        {"api": 1, "do": "check", "study": OWN, "set": {"density": "1.4 g/cm3"}}
    )
    assert good["ok"] and good["words"]["density"] == "1.4 g/cm3"
    made = _api.answer({"api": 1, "do": "translate", "study": OWN})
    assert any(x["word"] == "timestep" for x in made["ledger"])
    wrongs: list[object] = [{}, [], {"api": 2, "do": "about"}, {"api": 1, "do": "delete"}]
    assert all("error" in _api.answer(bad) for bad in wrongs)
    wrong = {"api": 1, "do": "check", "study": OWN, "set": {"colour": "red"}}
    assert "colour" in _api.answer(wrong)["error"]


def test_the_command_speaks_json_only(
    monkeypatch: pytest.MonkeyPatch, capsysbinary: pytest.CaptureFixture[bytes]
) -> None:
    ask = json.dumps({"api": 1, "do": "check", "study": OWN}).encode()
    monkeypatch.setattr(sys, "argv", ["kidepolku", "api"])
    monkeypatch.setattr(sys, "stdin", io.TextIOWrapper(io.BytesIO(ask)))
    assert not main()
    assert json.loads(capsysbinary.readouterr().out)["ok"]


@needs_lammps
def test_a_run_through_the_interface(tmp_path: Path) -> None:
    ask: dict[str, object] = {
        "api": 1,
        "do": "run",
        "study": OWN,
        "output": str(tmp_path / "run"),
    }
    ask["set"] = {"measure": "diffusion", "time": "20 ps"}
    done = _api.answer(ask)
    assert "error" not in done, done
    values = {v["name"]: v for v in done["results"][0]["values"]}
    # Liquid argon at 85 K and 1.35 g/cm3 diffuses at about 2e-9 m2/s.
    assert 0.5e-9 < values["diffusion"]["value"] < 5e-9
    assert values["diffusion"]["unit"] == "m^2/s"
    assert math.isfinite(values["diffusion"]["uncertainty"])


def test_fast_atoms_are_saved_more_often() -> None:
    slow = Study.parse(OWN, measure="diffusion", time="1000 ps", equilibrate="200 ps")
    fast = Study.parse(slow.text(), mass="1 g/mol", density="0.0338 g/cm3")
    strides = [
        int(line(x, "dump frames").split()[4]) * float(line(x, "timestep").split()[1])
        for x in (slow, fast)
    ]
    # 85 K: 0.133 nm/ps for argon and 0.84 nm/ps for a mass of 1 g/mol, in a box of 2.2 nm.
    assert strides[0] == pytest.approx(1240, abs=30)
    assert 150 < strides[1] <= 196


def _langevin(folder: Path, friction: float, spread: float) -> tuple[Path, Path]:
    """Write a gas with friction. Its diffusion is known for every end of the integral."""
    np = pytest.importorskip("numpy")
    rng = np.random.default_rng(1)
    n, gap, parts = 300, 0.2, 20
    keep = math.exp(-friction * gap / parts)
    kick = math.sqrt(spread * (1 - keep**2))
    v = rng.normal(size=(n, 3)) * math.sqrt(spread)
    x = rng.uniform(0, 5, (n, 3))
    with (folder / "t.xyz").open("w") as path, (folder / "v.dump").open("w") as speeds:
        for i in range(500):
            box = f'Lattice="50 0 0 0 50 0 0 0 50" step={10 * i} time_ps={i * gap:.6g}'
            path.write(f"{n}\n{box}\n")
            path.writelines("Ar {:.6f} {:.6f} {:.6f}\n".format(*(10 * (p % 5))) for p in x)
            speeds.write(f"ITEM: TIMESTEP\n{10 * i}\nITEM: NUMBER OF ATOMS\n{n}\n")
            speeds.write(
                "ITEM: BOX BOUNDS pp pp pp\n0 50\n0 50\n0 50\nITEM: ATOMS id vx vy vz\n"
            )
            rows = enumerate(v / 100, 1)
            speeds.writelines("{} {:.8g} {:.8g} {:.8g}\n".format(k, *p) for k, p in rows)
            for _ in range(parts):
                new = keep * v + kick * rng.normal(size=v.shape)
                x, v = x + (v + new) / 2 * gap / parts, new
    return folder / "t.xyz", folder / "v.dump"


def test_green_kubo_follows_the_known_integral(tmp_path: Path) -> None:
    friction, spread = 0.7, 0.05
    path, speeds = _langevin(tmp_path, friction, spread)
    for end in (0.4, 1, 2, 4):
        found = _fluid.green_kubo(path, speeds, 0, end=end)
        known = spread / friction * (1 - math.exp(-friction * end))
        assert abs(found.value - known) < 4 * found.error + 0.005 * known
    whole = _fluid.green_kubo(path, speeds, 0)
    slope, error, window = _fluid.diffusion(path, 0)
    assert whole.window == pytest.approx(window)
    assert abs(whole.value - spread / friction) < 4 * whole.error
    assert abs(whole.value - slope) < 4 * math.hypot(whole.error, error)
    assert whole.curve[0][1] == pytest.approx(3 * spread, rel=0.05)  # <v2> = 3 kT / m
    with pytest.raises(ValueError, match="can end between"):
        _fluid.green_kubo(path, speeds, 0, end=1000)
    with pytest.raises(ValueError, match="do not belong"):
        _fluid.green_kubo(path, _cut(speeds), 0, end=1)


def _cut(speeds: Path) -> Path:
    """Leave out the last frame of the velocities."""
    text = speeds.read_text()
    short = speeds.with_name("short.dump")
    short.write_text(text[: text.rindex("ITEM: TIMESTEP")])
    return short


@pytest.mark.parametrize(
    "words, message",
    [
        ("measure: green-kubo\nengine: GROMACS", "LAMMPS only"),
        ("measure: diffusion\nintegral: 1 ps", "belongs to"),
        ("measure: green-kubo\nintegral: 90 ps", "at most a tenth"),
        ("measure: green-kubo\nintegral: 1 fs", "too short"),
    ],
)
def test_green_kubo_words(words: str, message: str) -> None:
    text = "study: fluid\nsubstance: argon\ndensity: 1.35 g/cm3\ntemperature: 95 K\n"
    with pytest.raises(StudyError, match=message):
        Study.parse(text + "time: 100 ps\nequilibrate: 10 ps\n" + words)


@pytest.mark.skipif(not shutil.which("lmp"), reason="lmp")
def test_both_ways_to_diffusion_agree_in_a_real_liquid(tmp_path: Path) -> None:
    study = Study.parse(
        "study: fluid\nsubstance: argon\natoms: 500\ndensity: 1.35 g/cm3\n"
        "temperature: 110 K\ntimestep: 5 fs\ntime: 120 ps\nequilibrate: 20 ps\n"
        "measure: green-kubo\nengine: LAMMPS"
    )
    found = study.run(output=tmp_path).results[0]
    values = {name: (v.value, e.value) for name, v, e in found.values if e is not None}
    slope, a = values["diffusion"]
    integral, b = values["diffusion green-kubo"]
    assert 1e-9 < slope < 6e-9 and abs(slope - integral) < 5 * math.hypot(a, b)
    rows = (found.directory / "green-kubo.csv").read_text().splitlines()
    assert rows[0].startswith("time_ps,velocity") and len(rows) > 20
    # At the start the correlation is 3 kT / m.
    assert float(rows[1].split(",")[1]) == pytest.approx(
        3 * 8.314e-3 * 110 / 39.948, rel=0.05
    )
