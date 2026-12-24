"""Generate five short LAMMPS paths for the Studio diffusion example."""

import argparse
import hashlib
import json
from pathlib import Path

from kidepolku import (
    LAMMPS,
    NVT,
    Atom,
    Box,
    K,
    LennardJones,
    Simulation,
    System,
    e,
    fs,
    g_per_mol,
    kJ_per_mol,
    nm,
)


def main() -> None:
    """Keep the original runs and export only steps 20000 through 35800 for analysis."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("argon-replicas"))
    parser.add_argument("--executable", default="lmp")
    args = parser.parse_args()
    root = Path(args.output)
    samples = root / "samples"
    samples.mkdir(parents=True, exist_ok=False)
    atom = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
    box = Box.cubic((2.2 * 5 / 6) * nm)
    system = System.from_atoms([atom] * 125, box).on_grid((5, 5, 5))
    lj = LennardJones(0.996 * kJ_per_mol, 0.3405 * nm, 0.85125 * nm, shift=True)
    records = []
    for seed in range(101, 106):
        sim = Simulation(system, NVT(85 * K), 2 * fs, seed, lj)
        backend = LAMMPS(
            executable=args.executable,
            directory=root / str(seed),
            image_flags=True,
            dump_every=200,
            thermo_every=20,
        )
        run = sim.run(steps=35_800, backend=backend)
        # Keep the writer's exact bytes, including absolute steps and image counters.
        marker = b"ITEM: TIMESTEP\n"
        source = (run.directory / "trajectory.dump").read_bytes()
        start = source.index(marker + b"20000\n")
        window = source[start:]
        if window.count(marker) != 80:
            raise ValueError("Expected 80 regularly saved frames per seed.")
        sample = samples / f"argon-{seed}.dump"
        sample.write_bytes(window)
        records.append(
            dict(
                seed=seed,
                file=sample.name,
                sha256=hashlib.sha256(window).hexdigest(),
                original_sha256=hashlib.sha256(source).hexdigest(),
                input_sha256=hashlib.sha256(
                    (run.directory / "in.lammps").read_bytes()
                ).hexdigest(),
            )
        )
        print(sample, flush=True)
    settings = dict(
        first_step=20_000,
        last_step=35_800,
        stride=200,
        timestep_fs=2,
        fit_lags=[5, 20],
        paths=records,
    )
    (root / "samples.json").write_text(
        json.dumps(settings, indent=2) + "\n", encoding="utf-8"
    )
    print("In Analyze select the five sample dumps. Use all atoms and lags 5–20 (2–8 ps).")
    print("Check drift and the fit regime. This is a short NVT demonstration.")


if __name__ == "__main__":
    main()
