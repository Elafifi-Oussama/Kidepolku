# Review and prepare an isolated protein

Use this workflow to inspect missing heavy atoms, model the listed sites,
add hydrogens and save a separate PDB. It does **not** prepare a complex.
The ligand, waters, ions and all other HETATM records are excluded before
modelling. A ligand or metal can change the appropriate protonation state.
Use [the contact viewer](STUDIO_ANALYSIS.md#protein-and-ligand-in-one-pdb)
on the original file for protein–ligand distances.

## In Studio

From a source checkout with Python 3.12, run

```bash
python -m pip install ".[rdkit,openmm]"
kidepolku studio --offline
```

1. Choose **Analyze → Data source → Prepare protein · PDB**. Review the
   bundled BRD4 example or choose **My PDB file**. Supply the PDB and
   select one common label when alternate positions are present.
2. Enter pH and seed. Select **Review changes**. Inspect the termini,
   missing atoms, excluded species and partial occupancies. Review the
   source hash and site names under **Site details and source hash**.
   Stop if missing residues, the assembly or the ligand environment matter.
3. Confirm the model choices. Approve heavy-atom rebuilding separately
   when required. Only then select **Prepare protein**. The server checks
   the input, labels, provider versions, pH and seed against the review.
4. Choose a residue. Compare **Deposited** and **Prepared**. Gold halos
   in **Ball & stick** mark modelled heavy atoms. The original view uses
   the verified retained coordinates and only the model bonds joining
   those original sites. The camera refits each view. These are isolated
   views of one residue in the chain, not standalone amino acids.
5. Use **Save protein PDB** and **Preparation JSON** to keep the chain and
   modelling decisions together. Changing the source or settings clears
   the result. The portable preview only displays previously computed
   results for the example at pH 6, 7 or 8 with seed 42 and alternate A.

## Python

Use the `openmm` extra. Inspection and modelling do not need a connection.

```python
from kidepolku import ProteinPreparation

plan = ProteinPreparation.example(altloc="A")
print(plan.review)
print(plan.missing_atoms)
```

For another input, use `ProteinPreparation.open("structure.pdb")`. Supply
`altloc` only for a labelled structure. The example has a known missing
lysine side chain and uses the deposited chain boundaries. After reviewing
the choices above, continue in the same interpreter.

```python
result = plan.prepare(pH=7.0, seed=42, reviewed=True, rebuild_missing=True)
print(result.charge, result.provenance["variants"])
result.save("prepared-brd4")
```

The directory must be new or empty. The PDB has new serials. Join the
original and exported serials through the chain, residue number, residue name
and atom keys in the JSON. Original heavy positions must match exactly
when the output is read back. The PDB writer normalizes occupancy and
B-factor fields. Retain the original for experimental metadata. Record
hashes, force-field XML hash, selected variants and template names are
in the JSON. PDB files alone do not specify an Amber model.

## Continue in water

Use **Simulate in water** after preparation or call
`box = result.in_water(seed=84, nvt_steps=25, npt_steps=50)` in Python.
Review `box.review` before approving dynamics. The
[OpenMM workflow](OPENMM_TOOLS.md) packs a separate solvated system
from this exact isolated chain. The saved protein remains unchanged.

## Checked scope

- Single model, one named protein chain, 3–200 consecutive standard
  residues and up to 2,400 protein ATOM rows after alternate selection.
  The input is limited to 4 MiB. No existing protein hydrogens, zero
  occupancy, modified residues, insertion codes or explicit links.
  Disulfide declarations and detected S–S bonds require separate review.
- N, CA, C and O are required in each residue. A peptide C–N distance
  outside 0.10–0.17 nm triggers a chain-break error. This broad screen
  cannot establish stereochemistry or identify every clash. Declared
  SEQRES must match. In its absence, verify sequence completeness manually.
  No missing residues, loops or symmetry copies are generated.
- PDBFixer checks local heavy-atom templates, including terminal sites.
  Selected alternate sites with partial occupancy are treated as fully
  present. A common label across the model is a choice, not evidence
  of correlated conformations. Site reconstruction is uncertain.
- OpenMM Modeller places hydrogens on the isolated chain at the requested
  pH (6–8 here). It chooses variants using its own rules, including
  local hydrogen-bond geometry for neutral histidine. This is not a pKa
  calculation. The Reference platform and supplied seed control the
  example. Cross-version bitwise equality is not assumed.
- Amber ff14SB template matching and summing the NonbondedForce particle
  charges check the isolated protein charge. The total must be within
  0.000001 e of an integer. This cannot validate the force field or
  equilibrium. No solvent, ions, docking or dynamics are added, and the
  separate 1UBQ simulation protocol retains its existing input limits.

## Evidence

[PDB 3MXF](../src/kidepolku/data/ATTRIBUTION.md) reports Lys141 CD, CE
and NZ missing in REMARK 470. PDBFixer 1.12.0 identified the same three
sites independently from protein ATOM rows. Chain A has 127 residues,
15 retained sites at partial occupancy and 1,059 original heavy sites.
With [OpenMM 8.6.1 Modeller](https://docs.openmm.org/latest/api-python/generated/openmm.app.modeller.Modeller.html)
and [PDBFixer](https://github.com/openmm/pdbfixer), seed 42 and label A,
the isolated models gave the following results.

| pH | His77 template | H added | Total atoms | Charge (e) |
| ---: | --- | ---: | ---: | ---: |
| 6 | HIP | 1,060 | 2,122 | +2 |
| 7 | HID | 1,059 | 2,121 | +1 |
| 8 | HID | 1,059 | 2,121 | +1 |

HIP includes hydrogens on both ring nitrogens. HID retains the one on
the delta nitrogen. These choices do not establish the experimental
protonation of BRD4. [Independent readback tests](../tests/test_protein_review.py)
with MDAnalysis compare retained heavy sites by identity and position.
A second control on [1UBQ](https://doi.org/10.2210/pdb1UBQ/pdb) at pH 7
had 602 retained heavy sites, no missing heavy atoms, 629 added hydrogens
and zero total charge.
