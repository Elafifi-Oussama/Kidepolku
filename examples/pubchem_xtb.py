"""Inspect a public compound, then optimise an explicitly confirmed structure."""

import argparse
from pathlib import Path

from kidepolku import XTB, Ligand


def main() -> None:
    """Use a name or CID and show the selected record before calculation."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("compound", help="English name or positive PubChem CID")
    parser.add_argument("--confirm-cid", type=int)
    parser.add_argument("--charge", type=int, help="total charge number in units of e")
    parser.add_argument("--seed", type=int, help="seed for one RDKit geometry")
    parser.add_argument("--cache-dir", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument(
        "--offline", action="store_true", help="require a previously cached record"
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="prepare and preview input without xTB execution",
    )
    args = parser.parse_args()
    key = int(args.compound) if args.compound.isdecimal() else args.compound
    ligand = Ligand.from_pubchem(key, cache_dir=args.cache_dir, offline=args.offline)
    print(f"PubChem CID {ligand.cid}    {ligand.formula}    charge {ligand.charge}")
    print("SMILES", ligand.smiles)
    print(f"https://pubchem.ncbi.nlm.nih.gov/compound/{ligand.cid}")
    if args.confirm_cid is None:
        print(
            "Review identity, stereo and charge. To proceed supply --confirm-cid, --charge and --seed. This example assumes a singlet."
        )
        return
    if args.seed is None or args.charge is None:
        parser.error("Provide --seed and --charge with --confirm-cid.")
    study = ligand.quantum(
        confirm_cid=args.confirm_cid,
        charge=args.charge,
        multiplicity=1,
        seed=args.seed,
        method="GFN2-xTB",
    )
    engine = XTB(directory=args.output)
    if args.dry_run:
        print(study.translate(backend=engine))
        print(engine.command(study, max_steps=200))
        return
    result = study.optimize(backend=engine, max_steps=200)
    print("Iterations", result.iterations)
    print("Initial energy", result.initial.energy)
    print("Final energy", result.energy)
    print("Energy change", result.energy_change)
    print(result.directory / "optimized.xyz")
    print(result.export_csv(result.directory / "results.csv"))


if __name__ == "__main__":
    main()
