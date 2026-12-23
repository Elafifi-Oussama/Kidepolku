"""Optimize water and check its harmonic modes with one selected provider."""

import argparse

from kidepolku import DFTBPlus, Psi4, PySCF, Substance, TBLite


def main() -> None:
    """Run a local neutral singlet and retain the full calculation directory."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--engine", choices=("pyscf", "psi4", "tblite", "dftbplus"), default="pyscf"
    )
    selected = parser.parse_args().engine
    backend: PySCF | Psi4 | TBLite | DFTBPlus
    if selected == "tblite":
        method, basis, backend = "GFN2-xTB", None, TBLite()
    elif selected == "dftbplus":
        method, basis, backend = "SCC-DFTB", None, DFTBPlus()
    else:
        method, basis = "RHF", "STO-3G"
        backend = PySCF() if selected == "pyscf" else Psi4()

    study = Substance("water").quantum(method=method, basis=basis, charge=0, multiplicity=1)
    optimized = study.optimize(backend=backend)
    print("Energy change", optimized.energy_change)
    print("Geometry", optimized.directory / "optimized.xyz")
    modes = optimized.frequencies()
    print("Harmonic wavenumbers (negative means imaginary)", modes.wavenumbers)
    for message in modes.warnings:
        print("Warning", message)
    print("Modes", modes.directory / "frequencies.csv")


if __name__ == "__main__":
    main()
