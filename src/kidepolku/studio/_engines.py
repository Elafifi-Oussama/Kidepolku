"""Local engine inventory and one fixed, opt-in argon startup calculation."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import secrets
import sys
import tempfile
from importlib.metadata import PackageNotFoundError, version
from importlib.util import find_spec
from pathlib import Path

from .. import (
    GROMACS,
    LAMMPS,
    NVE,
    Atom,
    Box,
    K,
    LennardJones,
    MPa,
    OpenMM,
    Simulation,
    System,
    e,
    engines,
    fs,
    g_per_mol,
    kJ_per_mol,
    nm,
    ps,
)
from ..lammps.runner import LAMMPSRun
from ._science import Data, providers

_MD = ("OpenMM", "GROMACS", "LAMMPS")
_STEPS = 100


def _version(name: str) -> str | None:
    try:
        return version(name)
    except PackageNotFoundError:
        return None


def engine_inventory() -> Data:
    """Distinguish process discovery, task dependencies and actual execution."""
    packages = {
        key: _version(key)
        for key in (
            "openmm",
            "pdbfixer",
            "MDAnalysis",
            "openff-toolkit",
            "openff-interchange",
            "openff-forcefields",
            "openff-units",
            "numpy",
            "scipy",
            "vina",
            "meeko",
            "gemmi",
            "rdkit",
            "tblite",
            "pyscf",
        )
    }
    options = {
        info.name: dict(detected=info.detected, requirement=info.requirement)
        for info in engines()
    }
    options["Vina"] = dict(
        detected=find_spec("vina") is not None, requirement="kidepolku[docking]"
    )
    return dict(
        engines=options,
        packages=packages,
        providers=providers(),
        portable=sys.platform == "win32"
        and Path(sys.executable).with_name("install_openmm.py").is_file(),
    )


def _argon(engine: str, folder: Path) -> tuple[Simulation, OpenMM | GROMACS | LAMMPS]:
    atom = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
    sim = Simulation(
        system=System.from_atoms([atom] * 216, Box.cubic(2.2 * nm)).on_grid((6, 6, 6)),
        ensemble=NVE(initial_temperature=85 * K, shared_velocities=True),
        timestep=1 * fs,
        seed=42,
        potential=LennardJones.for_substance("argon"),
    )
    backend: OpenMM | GROMACS | LAMMPS
    if engine == "OpenMM":
        backend = OpenMM(directory=folder)
    elif engine == "GROMACS":
        backend = GROMACS(directory=folder)
    else:
        backend = LAMMPS(directory=folder, thermo_every=1, dump_every=1, block_size=10)
    return sim, backend


def argon_inputs(data: Data) -> Data:
    """Render the same control inputs without invoking any executable."""
    engine = data.get("engine")
    if set(data) != {"engine"} or engine not in ("GROMACS", "LAMMPS"):
        raise ValueError("Choose GROMACS or LAMMPS to preview native input files.")
    with tempfile.TemporaryDirectory() as work:
        folder = Path(work)
        sim, backend = _argon(engine, folder)
        if isinstance(backend, OpenMM):
            raise ValueError("OpenMM builds its system at runtime.")
        backend.prepare(sim, _STEPS)
        names = (
            ("run.mdp", "system.gro", "system.top")
            if engine == "GROMACS"
            else ("in.lammps", "system.data")
        )
        return {
            "files": {name: (folder / name).read_text(encoding="ascii") for name in names}
        }


def argon_check(root: Path, data: Data) -> Data:
    """Run only the shared, seeded NVE example. Never use the workspace molecule."""
    engine = data.get("engine")
    if (
        set(data) != {"engine", "confirmed"}
        or data["confirmed"] is not True
        or engine not in _MD
    ):
        raise ValueError("Confirm the 100-step argon check with OpenMM, GROMACS or LAMMPS.")
    info = next(item for item in engines() if item.name == engine)
    if not info.detected:
        raise ValueError(f"{engine} was not detected. Requires {info.requirement}.")
    folder = root / "engine-checks" / secrets.token_hex(8)
    sim, backend = _argon(engine, folder)
    run = sim.run(steps=_STEPS, backend=backend)
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(
        (
            "step",
            "time_ps",
            "temperature_K",
            "pressure_MPa",
            "potential_kJ_mol",
            "kinetic_kJ_mol",
            "total_kJ_mol",
        )
    )
    rows = run.thermo
    if len(rows) != _STEPS + 1:
        raise ValueError("Incomplete argon check. Inspect native output.")
    for i, row in enumerate(rows):
        values = (
            (i * fs).to(ps).value,
            row.temperature.to(K).value,
            row.pressure.to(MPa).value,
            row.potential_energy.to(kJ_per_mol).value,
            row.kinetic_energy.to(kJ_per_mol).value,
            row.total_energy.to(kJ_per_mol).value,
        )
        if row.step != i or not all(math.isfinite(x) for x in values):
            raise ValueError("Invalid argon samples. Inspect native output.")
        writer.writerow((i, *values))
    raw = (folder / "provenance.json").read_bytes()
    native = (
        run.engine_version if isinstance(run, LAMMPSRun) else json.loads(raw)["version"]
    )
    start, end = rows[0], rows[-1]
    result = dict(
        engine=engine,
        version=native,
        steps=_STEPS,
        folder=folder.relative_to(root).as_posix(),
        initial_K=start.temperature.to(K).value,
        final_K=end.temperature.to(K).value,
        initial_kJ_mol=start.total_energy.to(kJ_per_mol).value,
        final_kJ_mol=end.total_energy.to(kJ_per_mol).value,
        change_kJ_mol=(end.total_energy - start.total_energy).to(kJ_per_mol).value,
        provenance_sha256=hashlib.sha256(raw).hexdigest(),
        csv=out.getvalue(),
    )
    (folder / "check.json").write_text(
        json.dumps(result, indent=2, allow_nan=False), encoding="utf-8"
    )
    return result
