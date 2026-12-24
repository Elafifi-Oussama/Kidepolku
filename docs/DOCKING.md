# Dock one ligand in a known site

Use this experimental M68 profile to compare poses in a rigid receptor.
The control redocks JQ1 into the BRD4 pocket in [3MXF](https://doi.org/10.2210/pdb3MXF/pdb).
Only the location of the site comes from the deposited ligand when
setting up the search. Its crystal coordinates are held out of ligand
preparation and used later for comparison. This is a known-site control.
The receptor already has the conformation of the bound crystal structure.

For a mobile receptor after the search, [simulate one selected pose](COMPLEX_MD.md).
That step requires a separate protocol review and an MD charge assignment.

## Studio

From the source directory use a fresh Python 3.12 environment. The
optional docking extra includes OpenMM, PDBFixer, RDKit, Meeko, Gemmi,
SciPy and the Vina Python package. Wheel availability depends on platform.
The tested host was Linux x86-64. The core installation needs none of these.

```bash
python -m pip install ".[docking]"
kidepolku studio --offline --output studies
```

1. Open **Analyze → Dock ligand · Vina**. Review the ligand state,
   protein changes, site, seed and search effort. Select **Review docking**
   again after changing a setting. Confirm the plan and select **Run Vina**.
   Keep the panel open. A search can take minutes on one CPU.
2. Select a pose card. **Crystal overlay** adds the deposited ligand
   in pink to the predicted pose in gold. Compare poses 1 and 2, then use
   **Surface** and **Focus pair**. The cutoffs apply to predicted heavy
   atom positions only. The overlay contributes no contacts.
3. **Scores CSV**, **All poses · PDBQT** and **Docking JSON** cover the run.
   **Export CSV** and **Analysis JSON** follow the current pose and filter.
   The local output folder contains a new `docking-…` directory per search.
   These searches do not appear in the quantum and dynamics Results history.
   Opening the separate portable HTML displays a recorded run only.
4. To try another compound at this site, choose **Analyze → Prepare ligand ·
   3D**. Explicitly choose a form, check the structure, then select **Dock
   in BRD4**. This passes the exact reviewed SDF within the current session.
   No RMSD or overlay is offered against a different compound. The session
   keeps the last eight prepared ligands. Prepare again if the entry expired.

## Python

```python
from kidepolku import Docking, nm

plan = Docking.example()
print(plan.review)
```

After reviewing and accepting the changes, run in the same interpreter.

```python
result = plan.run(seed=42, exhaustiveness=8, reviewed=True)
for pose in result.poses:
    contacts = pose.structure.binding_pocket(within=0.40 * nm)
    print(pose.rank, pose.score_kcal_per_mol, pose.rmsd, len(contacts.contacts))
print(result.directory)
```

For another ligand use `Docking.example(ligand=prepared_ligand)`. The
[ligand preparation](LIGAND_PREPARATION.md) limits apply. Use at least
two heavy atoms and no ring of seven or more atoms for custom inputs.
Only the pinned JQ1 control uses the separate CCD graph with Cl, S and
a seven-membered ring.

For a local site Python accepts
`Docking.at_ligand(site, receptor=prepared_protein, ligand=prepared_ligand, box_size=2.2 * nm)`.
Use a [ProteinComplex](STUDIO_ANALYSIS.md#protein-and-ligand-in-one-pdb)
and [PreparedProtein](PROTEIN_PREPARATION.md) from the same PDB and
alternate choice. The original protein atom identities, positions, source,
output and bond hashes must match. Specify a box side from 1 through 3 nm
larger than the deposited ligand span. Review that it covers the intended
pocket and leaves room for the incoming ligand. Custom inputs do not
acquire a crystal RMSD. A controlled ethanol run exercises this route.
No biological activity is inferred.

## What was measured

- Receptor preparation used chain A, alternate A, pH 7 and seed 42. The
  isolated model removes JQ1, solvent and other heterogens. It rebuilds
  missing Lys141 CD, CE and NZ. The run record lists exact changes, termini
  and protonation choices. The rigid protein has 1,062 heavy sites.
- The [JQ1 chemical component](https://files.rcsb.org/ligands/download/JQ1.cif)
  records a formal charge of +1 and an H on NAP. The model uses that
  explicit form, independent of any prediction at pH 7. Check alternative
  states before interpreting the result. In particular, do not infer NAP
  acceptor chemistry from the earlier [geometric screen](INTERACTIONS.md).
  RDKit 2025.9.6 embeds a fresh ETKDGv3 conformer with seed 42, then
  minimizes with MMFF94s and verifies graph, coordinates and stereo.
- [Meeko](https://meeko.readthedocs.io/) 0.9.0 assigns AutoDock atom types
  and Gasteiger charges. PDBQT omits merged nonpolar H. The adapter checks
  retained receptor coordinates and net charge, allows equivalent terminal
  O/OXT labelling, and checks the ligand's one-based index map. Receptor
  names in the viewing PDB follow protein preparation. The PDBQT names of
  some H sites and terminal oxygen atoms may be permuted. Only the original
  ligand SDF preserves the complete starting chemical graph.
- [AutoDock Vina](https://autodock-vina.readthedocs.io/en/latest/docking_basic.html)
  1.2.7 runs in a separate local process with one CPU and a 600 s timeout.
  The cubic box uses the midpoint of the deposited ligand's coordinate
  extrema on each axis. The 3MXF centre is (2.84665, 1.5043, −0.2523) nm
  and side 2.2 nm. Vina receives (28.4665, 15.043, −2.523) Å and side
  22 Å. Search effort defaults to 8. The search returns up to five poses
  within 3 kcal/mol of the best score. Vina uses the default 0.375 Å grid
  spacing and 1 Å minimum pose separation. Keep the PDBQT inputs, raw
  output, energy table, search settings, log and SHA-256 record together.
- The first Vina energy column must agree with the PDBQT score.
  `pose.score` is the same empirical score converted with 4.184 kJ/kcal.
  Crystal RMSD uses all 31 heavy atoms and the minimum over 12 graph
  automorphisms preserving stereochemistry. Compute the square root of
  the mean squared Cartesian displacement in the protein frame, without a
  rigid fit of the ligand. Vina's own RMSD bounds compare against its
  best prediction and answer a different question.

### Measured results on the named example

| Search seed | Top score (kcal/mol) | Top crystal RMSD (nm) | Second score (kcal/mol) | Second RMSD (nm) |
| ---: | ---: | ---: | ---: | ---: |
| 42 | −7.947 | 0.05680 | −7.845 | 0.71207 |
| 17 | −7.942 | 0.05575 | −7.910 | 0.71438 |
| 73 | −8.005 | 0.05471 | −7.745 | 0.71396 |

All three searches used identical PDBQT inputs and effort 8. The native
Vina runs took about 64–73 s each here. The Python adapter reproduced the
seed 42 output byte for byte on this host. RDKit
[CalcRMS](https://www.rdkit.org/docs/source/rdkit.Chem.rdMolAlign.html)
agreed within 2 × 10⁻¹⁶ nm for all 15 poses. The integration test checks
the top pose against a 0.20 nm redocking threshold and compares every
returned RMSD against CalcRMS to 10⁻¹⁰ nm. Platforms can yield different
poses and rankings. These checks cover one known pocket.

At 0.40 nm, seed 42 pose 1 gives 53 heavy pairs and pose 2 gives 67.
The original deposited pocket gives 47. Contact counts use the prepared
receptor in the first two cases. More contacts do not establish a better
pose. The close scores despite different orientations illustrate ranking
ambiguity. No solvent mediation, receptor flexibility, unknown-site search,
experimental binding free energy, potency or safety is evaluated.

### References

- [3MXF, BRD4 and JQ1](https://doi.org/10.2210/pdb3MXF/pdb) and
  [data attribution and CCD checksum](../src/kidepolku/data/ATTRIBUTION.md).
- [Vina 1.2.0 methods](https://doi.org/10.1021/acs.jcim.1c00203) and
  [Python API](https://autodock-vina.readthedocs.io/en/latest/vina.html).
- Vina and Meeko are external optional packages under Apache-2.0 and
  LGPL-2.1 respectively. No provider code is bundled in Kidepolku.
