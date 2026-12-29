# The Kidepolku language · [العربية](KIDEPOLKU_LANGUAGE_AR.md)

You describe a study once. Kidepolku writes the input files of the engine you
choose, checks them, runs the engine and brings the results back in one form.
The words are the same in a file, in Python and in Studio.

```text
study: simulation

molecule water: 400
  model: SPC/E

molecule ethanol: 20
  smiles: CCO
  forcefield: openff-2.2.1
  charges: AM1-BCC

density: 0.95 g/cm3
temperature: 298.15 K

stage warm: 10 ps
  ensemble: NVT
stage run: 200 ps
  ensemble: NPT
  pressure: 1 bar

engine: all
```

```bash
kidepolku new simulation mine.study        # start from an example
kidepolku run mine.study --check           # read every default and problem
kidepolku translate mine.study             # write native files, run nothing
kidepolku run mine.study --engine GROMACS
kidepolku words cutoff                     # explain one word
```

## Rules of the text

- One line is `word: value`. Every value with a dimension carries its unit.
- `molecule NAME: COUNT` and `stage NAME: TIME` open a block. Indent its lines.
- A table names its columns and their units in the heading, for example
  `atoms: element charge[e] sigma[nm] epsilon[kJ/mol]`.
- `#` starts a comment at the beginning of a line or after a space.
- An unknown or unused word stops the study. The message gives the line.

## Describe any molecule

| Way | Use it for | Where the parameters come from |
| --- | --- | --- |
| `model: SPC/E` | rigid water, also SPC and TIP3P | the published model |
| `model: Na+` | Li+, Na+, K+, Rb+, Cs+, F-, Cl-, Br-, I- | [Joung and Cheatham](https://doi.org/10.1021/jp8001614), for the water of the study |
| `smiles:` or `file: x.sdf` | organic molecules, also charged ones | an OpenFF release that you name |
| `file: x.pdb` | a prepared protein | `forcefield: ff14SB` |
| `atoms:` and further tables | anything else | your own numbers |

Bonds and angles use k/2 (x − x₀)². Many papers leave out the factor one half,
so compare the formula first. A bond with `fixed` in place of the constant is
rigid. Torsions use k [1 + cos(nφ − phase)] and may repeat.
[A hand-written butane](../examples/studies/butane_table.study) ·
[ions in water](../examples/studies/sodium_chloride.study)

The ion values were fitted in one water model. SPC/E and TIP3P each have a set, and
Kidepolku takes the one that belongs to your water. SPC has none, so it is refused.
A box must be neutral. If yours is not, the message gives the lines to add.

If a `smiles` line leaves a stereo centre open, one isomer is made and the check
names it. Write the isomer that you study.

## A protein in water

```text
study: simulation

molecule protein: 1
  file: crambin.pdb
  forcefield: ff14SB
molecule sodium: 14
  model: Na+
molecule chloride: 14
  model: Cl-
molecule water: fill
  model: TIP3P

padding: 1 nm
cutoff: 0.9 nm
temperature: 300 K

stage warm: 10 ps
  ensemble: NVT
stage run: 100 ps
  ensemble: NPT
  pressure: 1 bar

engine: all
```

- `file` is a prepared PDB file: every atom, all hydrogens and complete chain ends.
  Nothing is added here. Several chains stay in their arrangement.
- `padding` makes a cube in which the protein can turn, with 1 nm around it. It
  needs exactly one molecule with more than three atoms.
- `fill` counts the water from the free volume at 0.997 g/cm3, the density of real
  water at 298 K. TIP3P and SPC/E are within about two percent of it. The check
  shows the number. An NPT stage finds the density of the model.
- Salt is written as ions. For a concentration *c* in mol/L and a box side *L* in nm,
  use 0.602 *c* *L*³ pairs. The 14 pairs above are 0.15 mol/L.
- ff14SB was developed with TIP3P. Other water gives a warning.
- Residues keep their names and numbers in the native files. Tools can use the
  groups `protein`, `protein_CA` and `protein_backbone`.

A run of some picoseconds shows that the setup works. It says nothing about the
protein.

## What happens to your text

1. **Parse.** Units are converted once. Molecules, box, interactions and stages
   become one model that belongs to no engine.
2. **Translate.** Each engine has one translator. It writes native files, the
   commands and a ledger that maps each word to its native line.
3. **Verify.** The engine computes the energy of the starting structure. Bonds,
   angles, torsions, Lennard-Jones and Coulomb energies are each compared with a
   separate double-precision program inside Kidepolku. A difference above the
   stated tolerance stops the run.
4. **Run.** The engine runs its own files. An exploding or shrinking system is
   refused.
5. **Collect.** Results get the same names, units, error estimate and file
   formats. The native files stay beside them.

For molecular calculations step 3 compares the nuclear repulsion, the number of
basis functions and the electrons of each spin.

The verification covers the starting structure and its energies. It cannot tell
whether a force field suits your question or whether a run was long enough.

## A method is refused, never replaced

| | LAMMPS | OpenMM | GROMACS |
| --- | --- | --- | --- |
| `thermostat` | **nose-hoover**, v-rescale, langevin | **nose-hoover**, langevin | **v-rescale**, nose-hoover, langevin |
| `barostat` | nose-hoover | monte-carlo | c-rescale |
| rigid bonds | one centre with up to three partners, or rigid water | any | any |
| fixed angle | in rigid water | in rigid water | in rigid water |
| two kinds of rigid water | yes | yes | no |

Bold is used when you leave the word out. The ledger and the result name it.
With `engine: all` an engine that lacks a method is left out and listed. If you
name that engine, the study stops and says which word is the problem.

| | PySCF | Psi4 | NWChem |
| --- | --- | --- | --- |
| RHF, UHF, PBE, BLYP, PBE0, B3LYP | yes | yes | yes |
| `optimize` | yes | yes | yes |
| `frequencies`, `infrared` | yes | yes | no, its forces have six decimals |
| `cores` above 1 | yes | yes | no |

B3LYP uses the VWN fit to the RPA, as Gaussian does. The energies use exact
integrals without density fitting. The basis set is written number by number
into each input. Shipped sets: STO-3G, 3-21G, 6-31G, 6-31G\*, 6-31G\*\*, 6-31+G\*,
6-311G\*\*, 6-311+G\*\*, 6-311++G\*\*, cc-pVDZ, cc-pVTZ, aug-cc-pVDZ, def2-SVP and def2-TZVP,
up to krypton where the set defines the element. For another set, save it from
[basissetexchange.org](https://www.basissetexchange.org) in the NWChem format
and write `basis: my.nw`.

GFN1-xTB, GFN2-xTB, PM7, SCC-DFTB and periodic PBE keep their
[fixed profiles](MOLECULAR_ENGINES.md) on xTB, tblite, MOPAC, DFTB+, CP2K and
Quantum ESPRESSO.

## Words

`kidepolku words --kind simulation` prints the same list. Add `--lang ar` for
Arabic.

<!-- words: start -->

### Simulation

| Word | Example | Meaning |
| --- | --- | --- |
| `study` | `simulation` | The kind of study. simulation takes any mixture of molecules. The others are energy, optimize, frequencies, infrared, fluid, solution and protein. |
| `engine` | `all` | The program that calculates. Write one name, or all to run every installed engine that can express the study and compare them. |
| `seed` | `42` | A whole number that fixes the random choices, so a study can be repeated. |
| `cores` | `4` | Processor cores for each engine. |
| `molecule` | `molecule water: 500` | A molecule with your own name and the number of copies. The indented lines say what it is: model, or smiles, or file, or atoms. In a molecular calculation, a name such as water or a file such as mine.xyz. |
| `fill` | `molecule water: fill` | In place of the number: this water fills the space that the other molecules leave free, at 0.997 g/cm3. Only for a named water, with box or padding. The check shows the number. |
| `model` | `SPC/E` | A named rigid water: SPC/E, SPC or TIP3P. Or one ion: Li+, Na+, K+, Rb+, Cs+, F-, Cl-, Br- or I-, with the Joung-Cheatham values for the SPC/E or TIP3P water of the study. In a fluid study, the published parameters of the substance. |
| `smiles` | `CCO` | The chemical graph as text. It needs a force field in a simulation. In a molecular calculation it gives a starting shape. |
| `file` | `ligand.sdf` | A file beside the study: an SDF file with one molecule and its bonds, or a prepared PDB file of a protein with all atoms, hydrogens and chain ends. |
| `forcefield` | `openff-2.2.1` | The parameters for smiles or file: an OpenFF release such as openff-2.2.1 for a small molecule, ff14SB for a protein. No default is chosen for you. |
| `charges` | `AM1-BCC` | How partial charges are made: AM1-BCC, which OpenFF was fitted with, or the faster Gasteiger. |
| `atoms` | `atoms: element charge[e] sigma[nm] epsilon[kJ/mol]` | In a molecule, a table with one atom per line. Each column has its unit in brackets. In a fluid study, the number of atoms. |
| `bonds` | `bonds: length[nm] k[kJ/mol/nm2]` | Two atom names, a length and a force constant for k/2 (r − r0)². Write fixed for a rigid bond. |
| `angles` | `angles: angle[deg] k[kJ/mol/rad2]` | Three atom names, an angle and a constant for k/2 (θ − θ0)². |
| `dihedrals` | `dihedrals: n phase[deg] k[kJ/mol]` | Four atom names and one cosine term k [1 + cos(nφ − phase)]. Repeat the atoms for more terms. |
| `impropers` | `impropers: n phase[deg] k[kJ/mol]` | The same cosine term for four atoms that are not a chain. |
| `box` | `3 3 6 nm` | One side or three sides of a rectangular periodic box. Give one of box, density and padding. |
| `density` | `0.997 g/cm3` | The starting density. It sets a cubic box from the masses. |
| `padding` | `1 nm` | The space on every side of the one large molecule. It sets a cubic box in which this molecule can turn. Water and ions may stand beside it. |
| `coordinates` | `start.xyz` | An XYZ file in ångström with all atoms in the order of the study. Without it, molecules are placed on a grid. |
| `cutoff` | `1 nm` | The distance where direct interactions end. Half the shortest side must be larger. |
| `vdw` | `cut` | cut ends the Lennard-Jones potential at the cutoff. shift also moves it to zero there. |
| `tail` | `yes` | Adds the average Lennard-Jones energy and pressure beyond the cutoff. The default is yes with cut and no with shift. |
| `coulomb` | `pme` | Long-range charges on a mesh. pme is the only choice. |
| `accuracy` | `1e-5` | The relative error of the Coulomb mesh. Use 1e-5 for production. |
| `mixing` | `Lorentz-Berthelot` | The rule for pairs of unlike atoms: Lorentz-Berthelot or geometric. |
| `pairs14` | `0.5 0.8333` | Factors of Lennard-Jones and Coulomb for atoms three bonds apart. OpenFF brings its own. |
| `ensemble` | `NPT` | NVE keeps the energy, NVT the temperature, NPT temperature and pressure. |
| `temperature` | `300 K` | The temperature of the bath and of the starting velocities. |
| `pressure` | `1 bar` | The target pressure of an NPT stage. |
| `thermostat` | `nose-hoover` | nose-hoover, v-rescale or langevin. Without this line each engine uses its first choice, which the ledger shows. |
| `barostat` | `c-rescale` | nose-hoover for LAMMPS, c-rescale for GROMACS, monte-carlo for OpenMM. |
| `coupling` | `100 fs` | The relaxation time of the thermostat. |
| `pcoupling` | `2 ps` | The relaxation time of the barostat. |
| `stage` | `stage run: 50 ps` | One part of the run with its length. Its indented lines replace the words of the study. Stages follow each other. |
| `time` | `100 ps` | The length of the run when there are no stages. |
| `timestep` | `2 fs` | The integration step. Use 1 fs or less when bonds with hydrogen can vibrate. |
| `minimize` | `1000` | The largest number of minimization steps before the first stage. 0 switches it off. |
| `sample` | `20 fs` | The time between two rows of temperature, pressure and energy. |
| `frames` | `100` | The number of saved structures in each stage. |
| `equilibrate` | `20 ps` | The start of the last stage that is left out of the averages. The default is one fifth. |
| `rdf` | `water.O water.O` | Two atoms, each written as molecule.atom, for the radial distribution function. In a protein, protein.CA means every C-alpha atom. |
| `native` | `native LAMMPS: compute vacf all vacf` | Lines in the engine's own language, indented below native LAMMPS, native GROMACS or native OpenMM. They reach the engine unchanged. A general check measures what they do to the starting structure. Every tool of the engine can be used this way. |
| `tool` | `tool msd: -sel water_O` | A GROMACS analysis that runs on the result of every engine, with its own options. Groups are System, a molecule such as water, an atom such as water_O, or protein_backbone. Find tools with: kidepolku tools |
| `groups` | `groups: ethanol ethanol` | Below a tool: the groups that it asks for, in order. Tools such as rms ask for two. |

### Molecular calculation

| Word | Example | Meaning |
| --- | --- | --- |
| `method` | `B3LYP` | The electronic method: RHF, UHF, PBE, BLYP, PBE0, B3LYP, GFN1-xTB, GFN2-xTB, PM7 or SCC-DFTB. |
| `basis` | `def2-SVP` | A shipped basis set, or a file in the NWChem format such as my.nw. Every number is written into the native input. |
| `charge` | `-1` | The total charge in units of e. |
| `multiplicity` | `2` | One plus the number of unpaired electrons. |
| `functions` | `spherical` | spherical uses five d functions, cartesian six. The default follows the basis set. |
| `grid` | `99 590` | Radial and angular points for each atom, for density functionals. |
| `solvent` | `water` | An implicit ALPB solvent, for GFN2-xTB on XTB only. |
| `geometry` | `geometry: nm` | The atoms with x y z in nanometre, one per line. It replaces molecule and smiles. |

### Other kinds

| Word | Example | Meaning |
| --- | --- | --- |
| `melt` | `500 K` | Start hotter: hold this temperature for the time of equilibrate, then cool down for the same time. Both parts come before the study and are not in its results. LAMMPS only. |
| `substance` | `argon` | argon, krypton, xenon, methane or neon. Write own to give sigma, epsilon and mass yourself. |
| `sigma` | `0.418 nm` | With substance: own, the distance where the pair energy is zero. |
| `epsilon` | `1.78 kJ/mol` | With substance: own, the depth of the pair energy. |
| `mass` | `30.07 g/mol` | With substance: own, the mass of one particle. |
| `quantum` | `Feynman-Hibbs 2` | Corrects the pair potential for quantum effects through the second order in Planck's constant. LAMMPS only. |
| `measure` | `diffusion` | diffusion calculates the self-diffusion coefficient from the paths of the atoms (Einstein). green-kubo also calculates it from their velocities, LAMMPS only. |
| `integral` | `4 ps` | Where the Green-Kubo integral ends. Without this line the value is the mean where the integral no longer grows. Use it to repeat a paper that names this time. |
| `compound` | `2519` | The PubChem number of the solute. Find it with: kidepolku search caffeine |
| `concentration` | `0.1 mol/L` | The concentration of the solute. |
| `salt` | `0` | Pairs of NaCl in a solution study, or mol/L in a protein study. |
| `structure` | `protein.pdb` | The PDB file with one protein chain. |
| `altloc` | `A` | Which alternate position to keep where the file has several. |
| `rebuild` | `yes` | Allows missing heavy atoms to be modelled. |
| `ph` | `7` | The pH that decides which groups carry a proton. |
| `warmup` | `0.2 ps` | The NVT start before the pressure is controlled. |
| `reviewed` | `yes` | Your approval of the prepared chain. It stays no until you change it. |

<!-- words: end -->

## Results

Each run gets a new numbered folder.

| File | Content |
| --- | --- |
| `request.study` | every word with its default, ready to run again |
| input files that you named | copied beside the request |
| `results.json` | values, errors, failures, engines left out, comparison |
| `ENGINE/translation.json` | commands and ledger |
| `ENGINE/verification.json` | energy terms of engine and reference |
| `ENGINE/series.csv` | temperature, pressure, energies, volume and density |
| `ENGINE/trajectory.xyz` | whole molecules in ångström. Above 200 MB only the solute is kept, in `solute.xyz` |
| `ENGINE/solute.csv` | RMSD from the start and radius of gyration of a protein or a large molecule, in nm |
| `ENGINE/start.pdb` | the starting box with residue names, for any viewer |
| `ENGINE/rdf.csv` | the pair named by `rdf` |
| `ENGINE/provenance.json` | versions, methods and SHA-256 of all files |
| native files | exactly as the engine wrote them |

Averages use the last stage without its first fifth, or without `equilibrate`.
A value without ± drifted or has too few independent samples.

## In Python

```python
from kidepolku import Study

study = Study.parse("""
study: energy
smiles: O
method: PBE0
basis: def2-SVP
engine: PySCF
""")
assert study.check().ok
native = study.translate("NWChem")
print(native.table())
print(native.files["input.nw"])
```

`study.run()` returns one result for each engine. `Study.read("mine.study")`
opens a file, and `study.save("copy.study")` writes one.

## Beyond the words

`native LAMMPS`, `native GROMACS` and `native OpenMM` pass lines in the engine's
own language through. A [general check](TOOLS.md#the-general-check-of-native-lines)
measures what they do. `tool msd: -sel water_O` runs a GROMACS
analysis on the result of every engine. `kidepolku tools` finds each tool of
each engine. See [every tool of every engine](TOOLS.md).

## In Studio

The first page builds a mixture with a form and writes the text for you.
Open **Language**. The editor explains the word under the cursor, checks the
text, shows the native files with the ledger, runs the study and opens saved
ones, with graphs and the box in 3D. **العربية** turns the page to Arabic. Studio reads input files only from
its own folder, so add them with **Add file**.

## Limits

- Boxes are rectangular. There are no virtual sites, so no TIP4P. Polarizable,
  reactive and other potentials can only be reached with native lines.
- Up to 100 000 atoms the energy is verified: at the start, for a slightly shaken
  structure and in the last frame. Water constants are those of the original papers, so the
  energy of TIP3P water differs by about 0.1 % from Amber files. Larger systems run with
  a warning.
- One computer with threads. No GPU and no MPI launch.
- Restarting a stopped run is not supported.
- `solution` and `protein` studies are prepared step by step. Their native files
  are in the run folder, and `translate` does not show them in advance.
- A `fluid` study drives OpenMM directly. Use `study: simulation` for a script.
- Engine checks, warnings and error messages are in English.
- With rigid water and 2 fs, the average energy of OpenMM differs from LAMMPS and GROMACS by
  0.3%. The timestep causes it. Use 0.5 to 1 fs when this matters.
- UHF and unrestricted density functionals can converge to an excited state.
  Compare the energy and S squared between engines.

[How this was validated](LANGUAGE_VALIDATION.md) ·
[How to add an engine](ARCHITECTURE.md)
