"""Review a public record, then run one exploratory neutral solute in water."""

import argparse
from pathlib import Path

from kidepolku import GROMACS, XTB, K, Ligand, OpenMM, fs, g_per_cm3, mol_per_liter, ps


def main() -> None:
    """The first invocation only displays the identity and proposed physical choices."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", help="PubChem name such as caffeine")
    parser.add_argument("--confirm-cid", type=int)
    parser.add_argument("--engine", choices=("OpenMM", "GROMACS"), default="OpenMM")
    parser.add_argument("--charges", choices=("Gasteiger", "AM1-BCC"), default="Gasteiger")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--cache-dir", type=Path)
    parser.add_argument("--output", type=Path, help="New or empty simulation directory")
    parser.add_argument(
        "--optimize", action="store_true", help="Start with a local GFN2-xTB optimisation"
    )
    parser.add_argument("--duration-ps", type=float, default=5)
    args = parser.parse_args()
    compound = Ligand.from_pubchem(
        args.name, offline=args.offline, cache_dir=args.cache_dir
    )
    print(compound.cid, compound.formula, compound.charge, compound.smiles)
    print(f"https://pubchem.ncbi.nlm.nih.gov/compound/{compound.cid}")
    print(f"One neutral solute, Sage with {args.charges} charges, TIP3P water.")
    print("Dynamics engine", args.engine)
    print("0.1 mol/L, target density 1 g/cm^3, NVT at 300 K, 1 fs timestep.")
    if args.confirm_cid is None:
        print("Review identity, protonation and model, then provide --confirm-cid.")
        return
    geometry = None
    if args.optimize:
        study = compound.quantum(
            confirm_cid=args.confirm_cid,
            charge=0,
            multiplicity=1,
            method="GFN2-xTB",
            seed=42,
        )
        geometry = study.optimize(backend=XTB())
        print("Keep the xTB folder", geometry.directory)
    solution = compound.dissolve(
        confirm_cid=args.confirm_cid,
        solvent="water",
        concentration=0.1 * mol_per_liter,
        density=1 * g_per_cm3,
        charges=args.charges,
        seed=42,
        geometry=geometry,
    )
    print("Box side", solution.side)
    run = solution.simulate(
        temperature=300 * K,
        duration=args.duration_ps * ps,
        sample_every=50 * fs,
        backend=OpenMM(directory=args.output)
        if args.engine == "OpenMM"
        else GROMACS(directory=args.output),
    )
    print("Waters", run.water_count, "Atoms", run.atom_count)
    print("Concentration", run.concentration, "Density", run.density)
    print("Packing relaxation", run.minimization.status, run.minimization.passes)
    print("Last sample", run.times[-1], run.temperature[-1], run.potential_energy[-1])
    print("Files", run.directory)
    print("Trajectory", run.trajectory)
    print("Includes the initial transient. No equilibration or solubility claim.")
    if len(run.times) >= 100:
        print(run.diagnose("temperature"))
    else:
        print("Too short for a correlation diagnostic. No uncertainty reported.")


if __name__ == "__main__":
    main()
