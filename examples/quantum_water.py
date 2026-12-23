"""Compare the same fixed water geometry or run a single local provider."""

import argparse

from kidepolku import NWChem, PySCF, Substance


def main() -> None:
    """Translate without providers or explicitly run the selected providers."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine", choices=("pyscf", "nwchem", "both"), default="pyscf")
    parser.add_argument("--dry-run", action="store_true", help="show input without running")
    args = parser.parse_args()
    study = Substance("water").quantum(
        method="RHF", basis="STO-3G", charge=0, multiplicity=1
    )
    print(study.parameters)
    for name, engine in (("pyscf", PySCF()), ("nwchem", NWChem())):
        if args.engine not in (name, "both"):
            continue
        if args.dry_run:
            print(study.translate(backend=engine))
            continue
        result = study.run(backend=engine)
        print(name, result.energy)
        print("Oxygen force", result.forces[0])
        print(result.export_csv(result.directory / "results.csv"))


if __name__ == "__main__":
    main()
