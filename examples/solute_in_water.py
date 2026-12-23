"""Review a public record, then run one exploratory solute in water."""

import argparse
from pathlib import Path

from kidepolku import (
    GROMACS,
    XTB,
    K,
    Ligand,
    OpenMM,
    bar,
    fs,
    g_per_cm3,
    mol_per_liter,
    nm,
    ps,
)


def main() -> None:
    """The first invocation only displays the identity and proposed physical choices."""
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--selection", type=Path, help="Local JSON from the visual chooser")
    inputs.add_argument("--formula", help="Molecular formula such as C8H10")
    inputs.add_argument("name", nargs="?", help="PubChem name such as caffeine")
    parser.add_argument("--confirm-cid", type=int)
    parser.add_argument(
        "--exact", action="store_true", help="Search complete names or synonyms only."
    )
    parser.add_argument("--page", type=int, default=1)
    parser.add_argument("--page-size", type=int, default=10)
    parser.add_argument(
        "--single-record",
        action="store_true",
        help="Use the original exact-name lookup and its separate cache.",
    )
    parser.add_argument("--engine", choices=("OpenMM", "GROMACS"), default="OpenMM")
    parser.add_argument("--charges", choices=("Gasteiger", "AM1-BCC"), default="Gasteiger")
    parser.add_argument(
        "--nacl-pairs", type=int, default=0, help="Number of additional NaCl pairs, 0 to 5."
    )
    parser.add_argument(
        "--counterion",
        choices=("Na+", "Cl-"),
        help="Balance a monovalent solute with one explicit counterion.",
    )
    parser.add_argument(
        "--pressure-bar", type=float, help="Request isotropic NPT instead of NVT."
    )
    parser.add_argument(
        "--water-structure",
        action="store_true",
        help="Report water O-O coordination and geometric water hydrogen bonds with MDAnalysis.",
    )
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--cache-dir", type=Path)
    parser.add_argument("--output", type=Path, help="New or empty simulation directory")
    parser.add_argument(
        "--optimize", action="store_true", help="Start with a local GFN2-xTB optimisation"
    )
    parser.add_argument("--duration-ps", type=float, default=5)
    args = parser.parse_args()
    if args.single_record and (args.page != 1 or args.page_size != 10 or args.exact):
        parser.error(
            "--single-record uses the legacy lookup and cannot take search options."
        )
    if args.selection:
        if args.single_record or args.page != 1 or args.page_size != 10 or args.exact:
            parser.error("--selection replays the original search. Omit search options.")
        compound = Ligand.from_selection(args.selection, cache_dir=args.cache_dir)
        if args.confirm_cid is not None and args.confirm_cid != compound.cid:
            parser.error("--confirm-cid does not match the visual selection.")
    elif args.single_record:
        if not args.name:
            parser.error("--single-record needs a name.")
        compound = Ligand.from_pubchem(
            args.name, offline=args.offline, cache_dir=args.cache_dir
        )
    else:
        page = Ligand.search(
            args.name,
            formula=args.formula,
            page=args.page,
            exact=args.exact,
            page_size=args.page_size,
            cache_dir=args.cache_dir,
            offline=args.offline,
        )
        if args.confirm_cid is None:
            print(page.describe(details=True))
            print("Review the candidates. Reuse this page offline with --confirm-cid CID.")
            return
        compound = page.choose(cid=args.confirm_cid)
        assert compound.search_choice is not None
        print(compound.search_choice.iupac_name, compound.search_choice.inchikey)
    print(compound.cid, compound.formula, compound.charge, compound.smiles)
    print(f"https://pubchem.ncbi.nlm.nih.gov/compound/{compound.cid}")
    print(f"One solute, Sage with {args.charges} charges, TIP3P water.")
    print("Dynamics engine", args.engine)
    bath = "NVT" if args.pressure_bar is None else f"NPT at {args.pressure_bar} bar"
    print(f"Initially 0.1 mol/L, target density 1 g/cm^3, {bath}, 300 K, 1 fs timestep.")
    if args.confirm_cid is None:
        print("Review identity, protonation and model, then provide --confirm-cid.")
        return
    geometry = None
    if args.optimize:
        study = compound.quantum(
            confirm_cid=args.confirm_cid,
            charge=int(args.counterion == "Cl-") - int(args.counterion == "Na+"),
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
        nacl_pairs=args.nacl_pairs,
        counterion=args.counterion,
    )
    print("Box side", solution.side)
    run = solution.simulate(
        temperature=300 * K,
        duration=args.duration_ps * ps,
        pressure=None if args.pressure_bar is None else args.pressure_bar * bar,
        sample_every=50 * fs,
        backend=OpenMM(directory=args.output)
        if args.engine == "OpenMM"
        else GROMACS(directory=args.output),
    )
    print("Waters", run.water_count, "Atoms", run.atom_count)
    print("Na+", run.sodium_count, "Cl-", run.chloride_count)
    print("Initial concentration", run.concentration, "Initial density", run.density)
    if run.pressure:
        print(
            "Last instantaneous pressure, volume and density",
            run.pressure[-1],
            run.volume[-1],
            run.densities[-1],
        )
    print("Packing relaxation", run.minimization.status, run.minimization.passes)
    print("Last sample", run.times[-1], run.temperature[-1], run.potential_energy[-1])
    print("Files", run.directory)
    print("Trajectory", run.trajectory)
    print("Includes the initial transient. No equilibration or solubility claim.")
    if args.water_structure:
        water = run.water_structure(
            edges=[i * 0.01 * nm for i in range(51)],
            max_distance=0.35 * nm,
            min_angle_degrees=150,
        )
        print(
            "Water O-O coordination below 0.35 nm, all frames", water.rdf.coordination[34]
        )
        print(
            "Last water O-H...O count, O-O < 0.35 nm and angle > 150 degrees",
            water.hydrogen_bonds[-1],
        )
    if len(run.times) >= 100:
        print(run.diagnose("temperature"))
        if run.pressure:
            print(run.diagnose("pressure"))
            print(run.diagnose("densities"))
    else:
        print("Too short for a correlation diagnostic. No uncertainty reported.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, RuntimeError, FileNotFoundError) as error:
        raise SystemExit(str(error)) from error
