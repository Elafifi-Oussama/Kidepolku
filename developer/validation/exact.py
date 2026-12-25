"""Checks with a known answer: energy conservation and published quantum energies.

    python developer/validation/exact.py drift OUT
    python developer/validation/exact.py quantum OUT

Rules fixed before the first run
  1. The fluctuation of the total energy in NVE must grow with the square of the timestep.
     The fitted order must lie between 1.8 and 2.2 on each engine.
  2. Every engine must give the published RHF energy of water to 1e-6 hartree. For H2 the
     book prints four decimals, so 5e-5 hartree is asked.
"""

import argparse
import csv
import json
import math
import statistics as st
from pathlib import Path

from kidepolku import Study
from kidepolku.quantum import BOHR_NM, HARTREE_KJ_MOL

# Crawford group, Programming Project 3, water in STO-3G. Coordinates in bohr.
# https://github.com/CrawfordGroup/ProgrammingProjects
WATER = (
    "O 0 -0.143225816552 0",
    "H 1.638036840407 1.136548822547 0",
    "H -1.638036840407 1.136548822547 0",
)
# Szabo and Ostlund, Modern Quantum Chemistry: H2 at 1.4 bohr in STO-3G.
H2 = ("H 0 0 0", "H 0 0 1.4")
PUBLISHED = {
    "water STO-3G": (WATER, -74.942079928192, 1e-6),
    "H2 STO-3G": (H2, -1.1167, 5e-5),
}


def drift(out: Path) -> int:
    """Measure the total energy fluctuation of one liquid against the timestep."""
    steps = (1, 2, 4, 8)
    rows: list[dict[str, object]] = []
    for engine in ("LAMMPS", "OpenMM", "GROMACS"):
        noise = []
        for dt in steps:
            run = Study(
                study="fluid",
                substance="argon",
                density="1.35 g/cm3",
                temperature="85 K",
                ensemble="NVE",
                timestep=f"{dt} fs",
                time="40 ps",
                engine=engine,
            ).run(output=out / "drift")
            with (run[0].directory / "series.csv").open() as stream:
                table = list(csv.DictReader(stream))
            total = [
                float(r["potential_kJ_mol"]) + float(r["kinetic_kJ_mol"])
                for r in table[len(table) // 5 :]
            ]
            slope = st.linear_regression(range(len(total)), total).slope
            noise.append(st.pstdev(total))
            rows.append(
                dict(
                    engine=engine,
                    timestep_fs=dt,
                    rms_kJ_mol=noise[-1],
                    drift_kJ_mol_per_atom_ns=slope / 216 / (10 * dt * 1e-6),
                )
            )
        order = st.linear_regression(
            [math.log(x) for x in steps], [math.log(x) for x in noise]
        ).slope
        rows.append(dict(engine=engine, order=order, passed=1.8 <= order <= 2.2))
    return _finish(out / "drift.json", rows)


def quantum(out: Path) -> int:
    """Compare every installed RHF engine with two published total energies."""
    rows: list[dict[str, object]] = []
    for name, (atoms, published, tolerance) in PUBLISHED.items():
        geometry = "\n".join(
            "  " + " ".join([s, *(repr(float(v) * BOHR_NM) for v in xyz)])
            for s, *xyz in (line.split() for line in atoms)
        )
        text = f"study: energy\nmethod: RHF\nbasis: STO-3G\ngeometry: nm\n{geometry}\n"
        run = Study.parse(text).run(output=out / "quantum")
        for result in run:
            energy = result["total energy"].value / HARTREE_KJ_MOL
            rows.append(
                dict(
                    molecule=name,
                    engine=result.engine,
                    hartree=energy,
                    published=published,
                    difference=energy - published,
                    passed=abs(energy - published) <= tolerance,
                )
            )
        rows += [
            dict(molecule=name, engine=e, message=m, passed=False) for e, m in run.failures
        ]
    return _finish(out / "quantum.json", rows)


def _finish(path: Path, rows: list[dict[str, object]]) -> int:
    path.write_text(json.dumps(rows, indent=1) + "\n")
    for row in rows:
        print(row)
    return 0 if all(r.get("passed", True) for r in rows) else 1


def main() -> int:
    """Run one group of checks."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("drift", "quantum"))
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    return {"drift": drift, "quantum": quantum}[args.action](args.out)


if __name__ == "__main__":
    raise SystemExit(main())
