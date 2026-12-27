"""Studies written before proteins, ions and filled water keep their native files."""

import hashlib
import json
import re
from dataclasses import replace
from importlib.util import find_spec
from pathlib import Path

import pytest

from kidepolku import Study
from kidepolku._translate import ENGINES, limits, translate
from kidepolku.study import TEMPLATES

np = pytest.importorskip("numpy")
ROOT = Path(__file__).parents[1]
# Made with the version before proteins (commit 9a55aa1) by the function digest() below.
RECORD = Path(__file__).parent / "fixtures" / "language" / "native.json"

HEAD = "study: simulation\nensemble: NVE\ntemperature: 300 K\ntime: 0.02 ps\nminimize: 0\n"
OWN = {
    "stages": """\
study: simulation
density: 0.997 g/cm3
cutoff: 0.8 nm
temperature: 300 K
minimize: 100
molecule w: 220
  model: SPC/E
stage warm: 0.4 ps
  ensemble: NVT
stage press: 0.4 ps
  ensemble: NPT
  pressure: 1 bar
stage hold: 1 ps
  ensemble: NVE
""",
    "shifted": HEAD
    + """\
vdw: shift
box: 2.3 nm
molecule ar: 100
  atoms: element sigma[nm] epsilon[K]
    Ar 0.3405 119.8
molecule kr: 80
  atoms: element sigma[nm] epsilon[K]
    Kr 0.36 171
""",
    "waters": HEAD
    + "box: 2.5 nm\nmolecule w: 220\n  model: SPC\nmolecule t: 10\n  model: TIP3P\n",
    "native": HEAD
    + "box: 2.5 nm\nmolecule w: 220\n  model: SPC/E\n"
    + "native GROMACS:\n  acc-grps = w_O\n  accelerate = 0.1 0 0\n"
    + "native LAMMPS:\n  compute vacf all vacf\n"
    + "native OpenMM:\n  f = mm.CustomExternalForce('x')\n  f.addParticle(atoms['w.O'][0], [])\n"
    + "  system.addForce(f)\n",
}
FILES = [
    *sorted((ROOT / "examples" / "studies").glob("*.study")),
    *sorted((ROOT / "docs" / "validation" / "language").glob("*.study")),
]


def studies() -> dict[str, str]:
    """Return every simulation study of the repository."""
    found = {f.name: f.read_text(encoding="utf-8") for f in FILES}
    return {k: v for k, v in found.items() if "study: simulation" in v} | OWN


def digest(text: str) -> str:
    """Hash a file. The last digits of sines differ between C libraries, so ten count."""
    number = r"-?\d+\.\d+(?:[eE][-+]?\d+)?"
    plain = re.sub(number, lambda m: f"{float(m[0]):.10g}", text)
    return hashlib.sha256(plain.encode()).hexdigest()[:32]


def translated(text: str) -> dict[str, str]:
    """Hash the native files of a study on every engine that takes it."""
    setup = Study.parse(text).setup()
    # The random start is compared elsewhere. These numbers are the same on any computer.
    grid = np.arange(3 * setup.atoms, dtype=float).reshape(-1, 3) / 1024
    setup = replace(setup, positions=grid, velocities=grid / 8)
    return {
        f"{engine}/{name}": digest(content)
        for engine in ENGINES
        if not limits(setup, engine)
        for name, content in translate(setup, engine).files.items()
    }


@pytest.mark.parametrize("name", studies())
def test_older_studies_keep_their_native_files(name: str) -> None:
    text = studies()[name]
    if "smiles" in text:
        if not (find_spec("openff") and find_spec("openmm")):
            pytest.skip("openff")
        text = text.replace("AM1-BCC", "Gasteiger")
    known = json.loads(RECORD.read_text(encoding="utf-8"))
    assert translated(text) == known[name]


@pytest.mark.skipif(not (find_spec("openff") and find_spec("openmm")), reason="openff")
def test_the_template_keeps_its_native_files() -> None:
    known = json.loads(RECORD.read_text(encoding="utf-8"))
    assert translated(TEMPLATES["simulation"]) == known["template"]
