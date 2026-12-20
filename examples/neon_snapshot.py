"""Diagnostic only: evaluate M3 on one periodically tiled M1 pilot endpoint."""

import argparse
import hashlib
import json
import math
import os
import shutil
import subprocess
from pathlib import Path

from kidepolku import MPa, fs
from kidepolku.lammps import ne3, stress
from kidepolku.neon import FILENAME, PARAMS_SHA256, PLUGIN_SHA256, SHA256


def evaluate(pilot: Path, output: Path, plugin: Path) -> None:
    """Preserve coordinates and velocities. No M3 trajectory or independent replicas."""
    root = ne3.verified_root(plugin)
    record = json.loads((pilot / "pressure.json").read_text())
    if (record["model"], record["atoms"], record["last_step"]) != ("M1", 1100, 7000):
        raise ValueError("Expected the completed 1100-site M1 pilot.")
    if record["files_sha256"][FILENAME] != SHA256 or record["minimum_angstrom"] < 1.21:
        raise ValueError("Failed M1 table or distance check.")
    output.mkdir(parents=True, exist_ok=False)
    for name in ("system.data", "trajectory.dump", FILENAME, "stress.dat"):
        data = (pilot / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != record["files_sha256"][name]:
            raise ValueError(f"Unverified pilot file {name}")
        if name != "stress.dat":
            (output / name).write_bytes(data)
    original = stress.read(
        pilot / "stress.dat",
        three_body=False,
        every=100,
        steps=7000,
        timestep=0.5 * fs,
        thermo=(),
    )[-1]
    # The 31 Å pilot box cannot contain the 20 Å Ne3 cutoff. Tiling adds
    # no independent information. A zero-step evaluation avoids relaxation.
    lines = [
        "units real",
        "atom_style atomic",
        "boundary p p p",
        "read_data system.data",
        "read_dump trajectory.dump 7000 x y z vx vy vz box yes replace yes",
        "replicate 2 2 2",
        "reset_timestep 0",
        *ne3.commands(),
        "neigh_modify delay 0 every 1 check yes one 5000 page 500000",
        "compute distances all pair/local dist",
        "compute closest all reduce min c_distances inputs local",
        "variable min_pair equal c_closest",
        "fix guard all halt 1 v_min_pair < 1.21 error hard",
        "thermo_style custom step temp press pe c_closest",
        "thermo_modify norm no lost error format float %.17g",
        *stress.commands(100, True),
        "run 0",
    ]
    (output / "in.lammps").write_text("\n".join(lines) + "\n")
    env = os.environ.copy()
    env.pop("LAMMPS_PLUGIN_PATH", None)
    exe = shutil.which("lmp")
    if not exe:
        raise FileNotFoundError("Install a compatible lmp.")
    with (output / "screen.txt").open("xb") as screen:
        subprocess.run(
            [exe, "-var", "ne3_root", str(root), "-in", "in.lammps"],
            cwd=output,
            env=env,
            stdout=screen,
            stderr=subprocess.STDOUT,
            check=True,
        )
    row = stress.read(
        output / "stress.dat",
        three_body=True,
        every=100,
        steps=0,
        timestep=0.5 * fs,
        thermo=(),
    )[0]
    direct = row.three_body
    if direct is None or any(
        abs((a - b - c).to(MPa).value) > 1e-8
        for a, b, c in zip(row.total, original.total, direct, strict=True)
    ):
        raise ValueError("The tiled kinetic and pair terms do not recover the M1 endpoint.")
    if not math.isclose(
        (row.pressure - original.pressure).value, direct.pressure.value, abs_tol=1e-8
    ):
        raise ValueError("Tiled pressure difference failed.")
    result = dict(
        method="static M3 on 2x2x2 copies of one M1 endpoint",
        M1_MPa=original.pressure.value,
        M3_MPa=row.pressure.value,
        delta_MPa=direct.pressure.value,
        source_hashes=record["files_sha256"],
        plugin_sha256=PLUGIN_SHA256,
        params_sha256=PARAMS_SHA256,
        output_hashes={
            p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in output.iterdir()
        },
    )
    (output / "snapshot.json").write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n"
    )
    print(original.pressure, row.pressure, direct.pressure)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pilot", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    evaluate(args.pilot, args.output, Path(os.environ["KIDEPOLKU_NEON_PLUGIN"]))
