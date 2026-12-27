# From a database to a simulation

[بالعربية](PREPARATION_AR.md)

## In Studio

1. **Search.** Write a name, a formula, SMILES, an InChIKey, a PDB number or a UniProt number.
2. Press **Simulate** beside the result. A UniProt entry offers its PDB entries and the
   AlphaFold model, which is a prediction.
3. **Review.** Each choice stands beside what it decides: chains, pH, isomer, charges.
   Below them you see what was removed, added and assigned, with the reason.
4. **Surroundings.** Water, salt, temperature, pressure, time and engine.
5. **Run.** Read the number of atoms and the rough time first.

**Open a file** on the first page does the same with your own `.pdb`, `.sdf`, `.mol` or `.smi`.

## On the command line

```bash
kidepolku prepare --pdb 1UBQ --salt 0.15 --time 100 --study
kidepolku prepare protein.pdb --set chains=A --set ph=6.5 --study
kidepolku prepare --cid 2244 --set protonation="pH 7" --study
kidepolku prepare --smiles "CC(=O)[O-].[Na+]" --name acetate --study
kidepolku run 1UBQ.study
```

The folder then holds the original record, the prepared file, `NAME.preparation.json` with
every decision, and `NAME.study`.

## What works and what does not

| Input | State |
| --- | --- |
| Neutral and charged organic molecules, salts with Li, Na, K, Rb, Cs | works, OpenFF |
| Open stereo centre | you choose the isomer |
| Proteins of standard amino acids, several chains, disulfides | works, ff14SB |
| Missing side chain atoms, MSE | rebuilt if you agree |
| Ligand, metal ion or DNA beside a protein | left out, with a warning |
| Residues missing inside a chain | refused. Use another entry or the AlphaFold model |
| Metals in a molecule, boron, silicon, radicals | refused |
| mmCIF files | not read yet |

## What you should know

- Hydrogens are placed by rules for the chosen pH. The rules do not see a buried acid or a
  metal. Read the warnings, and compare with measured pKa values where it matters.
- The default time is short. It proves that the setup works. A result about a protein needs
  many nanoseconds and several seeds.
- Gasteiger charges are a first try. OpenFF was fitted with AM1-BCC, which needs AmberTools
  on Linux.
