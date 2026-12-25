"""Checks with a known answer: energy conservation and published quantum energies.

    python developer/validation/exact.py drift OUT
    python developer/validation/exact.py quantum OUT

Rules fixed before the first run
  1. The fluctuation of the total energy in NVE must grow with the square of the timestep.
     The fitted order must lie between 1.8 and 2.2 on each engine.
     First written for the liquid, this failed on all three engines (1.46, 1.23, 0.92).
     The force of the cut potential jumps at 2.5 sigma, and each crossing adds a small
     random step. In double precision the liquid gives 1.23 with the jump and 2.03 without
     it. The rule now applies to a bound pair, which never reaches the cutoff. The liquid
     must keep its drift below 0.01 kJ/mol per atom and nanosecond.
     The pair uses 8, 16 and 32 fs. Below that OpenMM and GROMACS reach the rounding floor
     of mixed precision. A double precision GROMACS gives order 2.00 from 1 to 8 fs.
  2. Every engine must give the published RHF energy of water to 1e-6 hartree. For H2 the
     book prints four decimals, so 5e-5 hartree is asked.
"""

import argparse
import json
import math
import statistics as st
from dataclasses import replace
from pathlib import Path

from kidepolku import Study
from kidepolku._fluid import ENGINES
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
    """Measure the total energy of a bound pair and a liquid against the timestep."""
    liquid = Study(
        study="fluid",
        substance="argon",
        density="1.35 g/cm3",
        temperature="85 K",
        ensemble="NVE",
        time="40 ps",
    ).request()
    r = 1.2 * liquid.sigma
    pair = replace(liquid, positions=((0.5, 1, 1), (0.5 + r, 1, 1)), temperature=20.0)
    rows: list[dict[str, object]] = []
    for name, fluid, steps in (
        ("bound pair", pair, (8, 16, 32)),
        ("liquid", liquid, (1, 2, 4, 8)),
    ):
        for engine, start in ENGINES.items():
            noise = []
            for dt in steps:
                folder = out / "drift" / f"{name.replace(' ', '-')}-{engine}-{dt}fs"
                folder.mkdir(parents=True)
                count = 40_000 // dt // 10 * 10
                s = start(
                    replace(fluid, timestep=dt / 1000, steps=count, frame_stride=count),
                    folder,
                ).series
                kept = len(s.potential) // 5
                total = [a + b for a, b in zip(s.potential, s.kinetic, strict=True)][kept:]
                noise.append(st.pstdev(total))
                slope = st.linear_regression(range(len(total)), total).slope
                per_ns = slope / len(fluid.positions) / (10 * dt * 1e-6)
                rows.append(
                    dict(
                        system=name,
                        engine=engine,
                        timestep_fs=dt,
                        rms_kJ_mol=noise[-1],
                        drift_kJ_mol_per_atom_ns=per_ns,
                        **(dict(passed=abs(per_ns) < 0.01) if name == "liquid" else {}),
                    )
                )
            order = st.linear_regression(
                [math.log(x) for x in steps], [math.log(x) for x in noise]
            ).slope
            row = dict(system=name, engine=engine, order=order)
            if name == "bound pair":
                row["passed"] = 1.8 <= order <= 2.2
            rows.append(row)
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
