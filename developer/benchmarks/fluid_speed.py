"""Measure time, memory and disk of one argon study on the shared and the older route.

    python developer/benchmarks/fluid_speed.py [ps] [atoms]

Each case runs in its own process, so peak memory belongs to that case alone. Numbers
depend on the machine. Compare them only with runs on the same computer.
"""

import json
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path


def case(route: str, engine: str, ps: str, atoms: str) -> dict[str, object]:
    """Run one engine once and report what it cost."""
    from kidepolku import GROMACS, LAMMPS, OpenMM, Study
    from kidepolku._fluid import ENGINES

    study = Study(
        study="fluid",
        substance="argon",
        density="1.35 g/cm3",
        temperature="85 K",
        ensemble="NVE",
        time=f"{ps} ps",
        atoms=atoms,
        engine=engine,
    )
    fluid = study.request()
    with tempfile.TemporaryDirectory() as folder:
        out = Path(folder)
        begin = time.perf_counter()
        if route == "shared":
            ENGINES[engine](fluid, out)
        else:
            backend = {"LAMMPS": LAMMPS, "OpenMM": OpenMM, "GROMACS": GROMACS}[engine]
            study.simulation().run(fluid.steps, backend(directory=out / "run"))
        seconds = time.perf_counter() - begin
        size = sum(p.stat().st_size for p in out.rglob("*") if p.is_file())
    kinds = (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)
    memory = max(resource.getrusage(k).ru_maxrss for k in kinds) / 1024
    speed = fluid.steps * fluid.timestep / 1000 / seconds * 86400
    return dict(
        route=route,
        engine=engine,
        seconds=round(seconds, 2),
        ns_per_day=round(speed, 1),
        peak_MB=round(memory),
        disk_MB=round(size / 1e6, 1),
    )


def main() -> None:
    """Start one process for each route and engine."""
    if len(sys.argv) == 6 and sys.argv[1] == "case":
        print(json.dumps(case(*sys.argv[2:])))
        return
    ps, atoms = (*sys.argv[1:3], "100", "216")[:2] if len(sys.argv) < 3 else sys.argv[1:3]
    for engine in ("LAMMPS", "OpenMM", "GROMACS"):
        for route in ("older", "shared"):
            done = subprocess.run(
                [
                    sys.executable,
                    "-W",
                    "ignore",
                    __file__,
                    "case",
                    route,
                    engine,
                    ps,
                    atoms,
                ],
                capture_output=True,
                text=True,
            )
            lines = (done.stdout or done.stderr).strip().splitlines()
            print(lines[-1] if lines else f"{route} {engine} gave no output", flush=True)


if __name__ == "__main__":
    main()
