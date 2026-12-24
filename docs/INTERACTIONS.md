# Protein–ligand interaction geometry

Use a ligand already present in a single protein structure. The contact
screen keeps the heavy coordinates fixed. It does not place a ligand,
measure occupancy over time, calculate interaction energy or predict affinity.

## Inspect BRD4 and JQ1

1. In Studio open **Analyze → BRD4 + JQ1 · 3MXF example**. Choose **Expand**
   and leave the cutoff at 0.40 nm. Start with **Input PDB**. The deposited
   structure has no hydrogen coordinates, so no angles can be evaluated.
2. Select **N/O pairs**. Select Asn140 ND2 and JQ1 NAP to inspect the
   0.31485 nm distance. This is a heavy-atom separation.
3. Choose **Hydrogen source → Modelled H · pH 7** explicitly. Select
   **H-bond candidates**, then **Focus pair**. Compare HD21 and HD22.
   The H position and the dashed H···A segment change. The two heavy
   atoms remain fixed. **Fit** restores the wider view.
4. Switch back to **All contacts** before exporting the full set.
   **Export CSV** lists heavy pairs. **Geometry CSV** lists all tested
   triples for those pairs, including failures. **Analysis JSON** includes
   coordinates, the chosen source, serials, filter, criteria and hashes.
   The candidate filter counts pairs. Several triples can belong to a pair.

## Use Python

The example and its saved H coordinates require only the core package.

```python
from kidepolku import ProteinComplex, nm

model = ProteinComplex.example()
raw = model.interactions(within=0.40 * nm)
print(len(raw.contacts), raw.provenance["hydrogens"])
screen = model.interactions(within=0.40 * nm, hydrogens="recorded")
for pair in screen.contacts:
    for t in pair.tests:
        print(
            t.donor.name,
            t.hydrogen.name,
            t.acceptor.name,
            t.donor_acceptor,
            t.hydrogen_acceptor,
            t.angle_degrees,
            t.passes,
        )
print(len(screen.hydrogen_bond_candidates))
```

For your own file, see the [PDB selection and size limits](STUDIO_ANALYSIS.md#protein-and-ligand-in-one-pdb).
The default `hydrogens="pdb"` uses H sites in the selected protein or ligand.
An H needs exactly one explicit CONECT partner in the same residue.
Missing or ambiguous connectivity prevents assignment. Inspect
`provenance["hydrogens"]` for counts and rejected bond lengths. No bond
is inferred from proximity. D sites are omitted. An empty candidate
list can mean that no suitable H was present.

In Python, pass `hydrogens=prepared` for a [reviewed protein model](PROTEIN_PREPARATION.md)
created from the same input and alternate choice. This selects the protein
model as the sole H source. It replaces the input H layer for this screen.
The input hash, prepared PDB and bond hashes, atom mapping, identities
and original coordinates must agree. Only H on retained protein N/O sites
can contribute. Newly built heavy sites do not enter the pocket.
The original protein and ligand serials refer to the complex. Modelled H
serials refer to the separate prepared PDB.

## What the filters mean

The inclusive contact radius applies first. Direct protein–ligand CONECT
pairs are marked `linked` and excluded from the angle screen. Remaining
pairs of carbon atoms are `carbon`. Pairs of two N/O atoms are `polar`.
All others are `other`. These element filters cannot establish hydrophobic
interactions or chemical donor and acceptor assignments.

For each N/O pair check both directions where an explicit D–H link exists.
D denotes the donor heavy atom and A the potential acceptor. Require
0.06 ≤ D–H ≤ 0.13 nm for the link. Calculate the angle between H→D
and H→A. Retain the H···A distance for inspection. The local screening
rule requires **0.20 ≤ D···A < 0.35 nm and D–H···A > 150°**.
Equality at 0.35 nm or 150° fails. A tighter contact cutoff can hide
otherwise eligible triples. These are geometric choices for this view.
Check the protonation state, acceptor chemistry and local environment
independently. No pKa calculation, water bridges or symmetry mates enter
this screen.

## Chemical interpretation for JQ1

The JQ1 entry in the [wwPDB Chemical Component Dictionary](https://files.rcsb.org/ligands/download/JQ1.cif)
specifies charge +1 and a hydrogen on NAP. For that explicit form NAP is
a proton-bearing aromatic nitrogen. Do not count the geometry below as
an accepted hydrogen bond to NAP. The screen uses elements and coordinates
only. The separate [docking control](DOCKING.md) carries the CCD graph.

## Numerical checks

[PDB 3MXF](https://doi.org/10.2210/pdb3MXF/pdb), JQ1 A:1 and altloc A
give 47 heavy contacts across 10 residues at 0.40 nm, with 28 C–C, 3 N/O
and 16 other pairs. The optional [saved layer](../src/kidepolku/data/ATTRIBUTION.md)
uses 228 H sites on retained protein N/O atoms. The isolated protein was
prepared with PDBFixer 1.12.0 and OpenMM 8.6.1 at pH 7, seed 42, after
rebuilding missing Lys141 atoms. JQ1 and solvent were absent during H
placement. The saved layer is restricted to this exact input and choice.
The original X-ray file contains none of these calculated positions.

| Asn140 donor | H | JQ1 site | D···A (nm) | H···A (nm) | Angle (°) | Pass |
| --- | --- | --- | ---: | ---: | ---: | --- |
| ND2 | HD21 | NAP | 0.31485 | 0.21794 | 162.58 | Yes |
| ND2 | HD22 | NAP | 0.31485 | 0.37652 | 46.06 | No |
| ND2 | HD21 | NAO | 0.36682 | 0.28213 | 142.74 | No |
| ND2 | HD22 | NAO | 0.36682 | 0.39825 | 64.82 | No |

At 0.60 nm, MDAnalysis 2.11.0 read the original and prepared PDB files
separately. Comparing `calc_bonds` and `calc_angles` by serial gave a
maximum distance difference below 2.24 × 10⁻⁷ nm across 508 heavy pairs
and 15 H···A distances. The maximum angle difference was below 0.000105°
for the 15 triples. Both calculations passed one triple. Agreement checks
the arithmetic. It cannot validate predicted H positions experimentally.
