# Prepare one isolated ligand

Use Python 3.12 with the optional RDKit extra. From the repository run

```bash
python -m pip install ".[rdkit]"
kidepolku studio --offline
```

Choose **Analyze → Prepare ligand · 3D**. The first example uses the stored
[aspirin record, PubChem CID 2244](https://pubchem.ncbi.nlm.nih.gov/compound/2244).
To use a selected search result, open compound details and choose **Prepare
ligand** there. This uses the verified record. It does not import coordinate edits.
For local input, choose **My SMILES**, supply an isomeric SMILES and press
**Review ligand**. This field does not query PubChem. The separate public
search in the workspace sends queries to PubChem when online.

1. Compare the 2D structures, hydrogen counts and formal charges. Choose a
   card and confirm after review. Recheck the form after any seed or source change.
2. Select **Prepare ligand**. In the portable preview, **View recorded model**
   opens a previously prepared example with seed 42. There is no live chemistry
   provider in that HTML file.
3. In **Ball & stick**, the gold halo marks the heavy site at which the two
   choices differ. Select an atom to see its one-based SDF index and formal
   charge. Sticks show connectivity only. Use the 2D drawings for bond orders.
4. Keep the **Save ligand SDF** and **Preparation JSON** downloads together. Use **Review
   forms** to prepare a second form. Save the two pairs in different folders.

## Python

```python
from kidepolku import LigandPreparation
from kidepolku.studio import example

plan = LigandPreparation.from_pubchem(example(2244), confirm_cid=2244, seed=42)
print(plan.review)
```

Read the identity and options. When the anion is the intended chemical
species, continue in the same interpreter.

```python
model = plan.prepare(form="carboxylate", reviewed=True)
print(model.formula, model.charge)
model.save("aspirin-anion")
```

For a local graph try `plan = LigandPreparation.from_smiles("CCN")`, then
inspect `plan.forms` and choose `"amine"` or `"ammonium"` explicitly. The
output directory must be new or empty. The JSON includes the exact input
SMILES, input and SDF SHA-256, source record hashes and CID when applicable,
choices, selected form, RDKit version, seed and the formal charges in SDF
order. A CID identifies the starting record only. Keep the JSON private if
the input structure is confidential.

## Scientific limits

- One connected, sanitizable carbon-containing graph of H, C, N, O and F.
  Use up to 256 SMILES characters and at most 64 atoms including H in
  every option. Supported net charge is −1, 0 or +1 e. No radicals, atom
  maps, isotopes, separate H atoms or unknown tetrahedral or E/Z stereo.
  Bracket H counts such as `[NH3+]` are allowed. Stereo screening uses
  RDKit FindPotentialStereo and is limited to its supported perception.
- Exactly one matching carboxylic acid/carboxylate or primary aliphatic
  amine/ammonium site and no other formally charged atom allows a local
  one-proton edit. See the recorded SMARTS and one-based heavy atom index.
  The carboxyl carbon must be bonded to carbon. The nitrogen must have one
  heavy neighbor, a neutral tetrahedral carbon. Other sites are left as
  supplied. With zero or multiple matches, or another formal charge, only
  **As supplied** is offered. This does not exclude other possible forms.
  No pKa calculation, pH assignment, tautomer enumeration or population ranking.
- RDKit 2025.9.6 with explicit H, one seeded ETKDGv3 embedding on one
  thread and MMFF94s minimization capped at 500 iterations. Missing
  parameters, embedding failure or nonconvergence stop generation. A local
  minimum does not establish a global minimum or a bound pose.
- The V2000 SDF uses angstroms rounded to four decimals. Studio reads those
  coordinates in nm. Heavy sites retain input parse order followed by H.
  The readback checks ordered elements, formal charges, indexed bonds and
  orders, distances below 0.5 Å, RDKit distance-based connectivity
  (van der Waals method, factor 1.3) and isomeric SMILES after deriving
  stereo from 3D. Distance checks are conservative and may reject unusual
  geometries. They cannot rule out every steric clash.
- These files contain no partial-charge or simulation parameter assignment.
  Charged SDFs are for external readers supporting formal charge. The
  separate Studio calculation and neutral structure import limits remain
  in force. No receptor, docking, affinity or dynamics are involved.

## Offline controls

| Input | Choice | Formula | H | Atoms | Charge (e) |
| --- | --- | --- | ---: | ---: | ---: |
| Aspirin, CID 2244 | carboxylic acid | C9H8O4 | 8 | 21 | 0 |
| Same source | carboxylate | C9H7O4− | 7 | 20 | −1 |
| CCN | amine | C2H7N | 7 | 10 | 0 |
| CCN | ammonium | C2H8N+ | 8 | 11 | +1 |
| Caffeine, CID 2519 | as supplied | C8H10N4O2 | 10 | 24 | 0 |

See [regression tests](../tests/test_ligand_preparation.py),
[RDKit embedding](https://www.rdkit.org/docs/source/rdkit.Chem.rdDistGeom.html)
and [MMFF optimization](https://www.rdkit.org/docs/source/rdkit.Chem.rdForceFieldHelpers.html).
