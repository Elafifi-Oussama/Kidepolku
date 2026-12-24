"""Review the isolated BRD4 chain and its water box before running local OpenMM."""

import json

from kidepolku import OpenMM, ProteinPreparation, kJ_per_mol, nm


def main() -> None:
    """Require two separate approvals for preparation and dynamics."""
    plan = ProteinPreparation.example(altloc="A")
    print(json.dumps(plan.review, indent=2))
    print("Missing heavy atoms", plan.missing_atoms)
    print("The 3MXF ligand, crystal waters and ions will be excluded.")
    if input("Rebuild these sites and prepare at pH 7 with seed 42? [yes/no] ") != "yes":
        return
    protein = plan.prepare(pH=7, seed=42, reviewed=True, rebuild_missing=True)
    box = protein.in_water(
        seed=84, nvt_steps=25, npt_steps=50, ca_restraint=500 * kJ_per_mol / nm**2
    )
    print(json.dumps(box.review, indent=2))
    if input("Run this short OpenMM control on the local CPU? [yes/no] ") != "yes":
        return
    run = box.run(backend=OpenMM(), reviewed=True)
    print(run.directory)
    print(run.temperature, run.pressure, run.density, sep="\n")
    print("Final Cα RMSD (nm)", run.measurements["metrics"]["ca_rmsd"]["values"][-1])
    print("This short startup cannot establish equilibrium or protein stability.")


if __name__ == "__main__":
    main()
