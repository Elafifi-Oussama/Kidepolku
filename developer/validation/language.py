"""Compare every translation of the study language and save the numbers.

Run: python developer/validation/language.py OUTPUT_FOLDER
Part one gives the starting energy of 13 systems by term on three classical engines and in
the independent reference. Part two gives 14 molecular energies on three quantum engines.
"""

import json
import sys
import tempfile
from pathlib import Path

from kidepolku import Study, _electrons, _md
from kidepolku._translate import ENGINES, limits, translate

HEAD = "study: simulation\nensemble: NVE\ntemperature: 300 K\ntime: 0.02 ps\nminimize: 0\n"
SAGE = "  forcefield: openff-2.2.1\n  charges: Gasteiger\n"
FLEXIBLE = "  forcefield: openff_unconstrained-2.2.1\n  charges: Gasteiger\n"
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
  angles: angle[deg] k[K/rad2]
    C1 C2 C3 114 62500
    C2 C3 C4 114 62500
  dihedrals: n phase[deg] k[K]
    C1 C2 C3 C4 1 0 355.03
    C1 C2 C3 C4 2 180 -68.19
    C1 C2 C3 C4 3 37.5 791.32
"""


def _smiles(name: str, graph: str, count: int, field: str = SAGE) -> str:
    return f"molecule {name}: {count}\n  smiles: {graph}\n{field}"


def _pair(one: str, two: str) -> str:
    rows = "  atoms: element sigma[nm] epsilon[K]\n    "
    return f"molecule a: 100\n{rows}{one}\nmolecule b: 60\n{rows}{two}\n"


ION = "molecule na: 20\n  atoms: element charge[e] sigma[nm] epsilon[kJ/mol]\n    Na 1 0.216 1.475\n"
CLASSICAL = {
    "rigid SPC/E water": "density: 0.997 g/cm3\nmolecule w: 500\n  model: SPC/E\n",
    "benzene": "density: 0.6 g/cm3\n" + _smiles("bz", "c1ccccc1", 50),
    "formamide in SPC/E water": "density: 0.7 g/cm3\n"
    + _smiles("fa", "NC=O", 40)
    + "molecule w: 150\n  model: SPC/E\n",
    "acetic acid, all bonds flexible": "timestep: 1 fs\nsample: 10 fs\ndensity: 0.6 g/cm3\n"
    + _smiles("aa", "CC(=O)O", 60, FLEXIBLE),
    "cyclopropane": "density: 0.4 g/cm3\n" + _smiles("cp", "C1CC1", 80),
    "cyclobutane": "density: 0.45 g/cm3\n" + _smiles("cb", "C1CCC1", 60),
    "dimethyl sulfoxide": "density: 0.6 g/cm3\n" + _smiles("ds", "CS(=O)C", 50),
    "ethanol, AM1-BCC": "density: 0.5 g/cm3\n"
    + _smiles("et", "CCO", 70, SAGE.replace("Gasteiger", "AM1-BCC")),
    "sodium acetate in TIP3P water": "density: 0.4 g/cm3\n"
    + _smiles("ac", "CC(=O)[O-]", 20)
    + ION
    + "molecule w: 120\n  model: TIP3P\n",
    "hand-written charged butane, geometric rule, phase 37.5 deg": "mixing: geometric\n"
    "pairs14: 0.5 0.75\ntimestep: 1 fs\nsample: 10 fs\nbox: 2.4 2.6 3.4 nm\n" + BUTANE,
    "argon and krypton, shifted": "vdw: shift\nbox: 2.3 nm\n"
    + _pair("Ar 0.3405 119.8", "Kr 0.36 171"),
    "argon and xenon, geometric rule, tail": "mixing: geometric\nbox: 2.3 nm\n"
    + _pair("Ar 0.3405 119.8", "Xe 0.4 230"),
    "methane": "density: 0.25 g/cm3\n" + _smiles("me", "C", 100),
}
SHAPES = {
    "water": "O 0 0 0.01173; H 0 0.07572 -0.04692; H 0 -0.07572 -0.04692",
    "oxygen": "O 0 0 0; O 0 0 0.121",
    "silane": "Si 0 0 0; H 0.08544 0.08544 0.08544; H -0.08544 -0.08544 0.08544; "
    "H -0.08544 0.08544 -0.08544; H 0.08544 -0.08544 -0.08544",
    "HGa-AsH": "Ga 0 0 0; As 0 0 0.23; H 0 0.14 -0.06; H 0.13 0 0.29",
    "hydrogen chloride": "H 0 0 0; Cl 0.01 0.02 0.126",
    "methyl": "C 0 0 0; H 0.1079 0 0; H -0.05395 0.09344 0; H -0.05395 -0.09344 0",
    "nitrite": "N 0 0 0; O 0.106 0.065 0; O -0.106 0.065 0",
    "phosphine": "P 0 0 0; H 0.119 0 -0.077; H -0.0595 0.103 -0.077; H -0.0595 -0.103 -0.077",
}
MOLECULAR = (
    ("water", 0, 1, "RHF", "6-31G*"),
    ("water", 0, 1, "B3LYP", "6-31G*"),
    ("water", 0, 1, "PBE0", "def2-TZVP"),
    ("water", 1, 2, "UHF", "cc-pVDZ"),
    ("water", 1, 2, "B3LYP", "6-31+G*"),
    ("oxygen", 0, 3, "PBE", "def2-SVP"),
    ("oxygen", 0, 3, "BLYP", "6-31G*"),
    ("silane", 0, 1, "PBE0", "cc-pVDZ"),
    ("HGa-AsH", 0, 1, "RHF", "def2-SVP"),
    ("HGa-AsH", 0, 1, "PBE", "def2-SVP"),
    ("hydrogen chloride", 0, 1, "RHF", "cc-pVTZ"),
    ("methyl", 0, 2, "UHF", "6-311G**"),
    ("nitrite", -1, 1, "PBE0", "aug-cc-pVDZ"),
    ("phosphine", 0, 1, "B3LYP", "3-21G"),
)


def classical() -> list[dict[str, object]]:
    """Return the energy terms of each system in kJ/mol."""
    rows: list[dict[str, object]] = []
    for name, text in CLASSICAL.items():
        setup = Study.parse(HEAD + text).setup()
        exact = _md.reference(setup)
        assert exact is not None
        for engine in ENGINES:
            row: dict[str, object] = dict(system=name, atoms=setup.atoms, engine=engine)
            if problems := limits(setup, engine):
                row["refused"] = problems[0]
            else:
                folder = Path(tempfile.mkdtemp())
                _md.write(translate(setup, engine), folder)
                found = _md._verify(setup, engine, folder, None)
                row["terms"] = [
                    dict(
                        term=c.term,
                        engine=c.engine,
                        reference=c.reference,
                        allowed=c.tolerance,
                        ok=c.ok,
                    )
                    for c in _md.compare(setup, found, exact)
                ]
            rows.append(row)
            print(row, flush=True)
    return rows


def molecular() -> list[dict[str, object]]:
    """Return energies in hartree and the largest difference of a force component."""
    rows: list[dict[str, object]] = []
    for name, charge, multiplicity, method, basis in MOLECULAR:
        shape = "".join(f"  {x.strip()}\n" for x in SHAPES[name].split(";"))
        request = Study.parse(
            f"study: energy\ncharge: {charge}\nmultiplicity: {multiplicity}\n"
            f"method: {method}\nbasis: {basis}\ngeometry: nm\n{shape}"
        ).electrons()
        assert request is not None
        first = None
        for engine in _electrons.ENGINES:
            point = _electrons.point(request, engine, Path(tempfile.mkdtemp()) / "run")
            first = first or point
            pairs = zip(point.gradient, first.gradient, strict=True)
            gap = max(abs(a - b) for p, q in pairs for a, b in zip(p, q, strict=True))
            row: dict[str, object] = dict(
                molecule=name,
                charge=charge,
                multiplicity=multiplicity,
                method=method,
                basis=basis,
                functions=request.functions,
                engine=engine,
                version=point.version,
                energy_hartree=point.energy,
                difference_from_PySCF_hartree=point.energy - first.energy,
                largest_gradient_difference_hartree_per_bohr=gap,
                spin_square=point.spin_square,
            )
            rows.append(row)
            print(row, flush=True)
    return rows


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    for title, rows in (("molecular", molecular()), ("classical", classical())):
        text = "\n".join(json.dumps(r) for r in rows) + "\n"
        (out / f"{title}.jsonl").write_text(text, encoding="utf-8")
