# Kidepolku

[Project website](https://kidepolku.fi) · [Kidepolku on YouTube](https://www.youtube.com/@Kidepolku/videos)

Kidepolku helps researchers describe a molecular simulation in Python,
check units and geometry, and trace results back to the inputs and engine.
Start with a local plan or choose an installed engine to run a small study.

## Install

The [Linux installer and the Windows setup program](docs/INSTALL.md) include
the engines. Then run `kidepolku doctor --test`.

## Start Kidepolku Studio

From a checkout, use Python 3.11+ and open the private local link printed
by the second command.

```bash
python -m pip install ".[rdkit]"
kidepolku studio
```

[Studio](docs/STUDIO.md) includes six offline examples. Search PubChem by
name, formula or SMILES, inspect 2D and 3D structures, and select atoms to
measure distances or angles. Review the Python request and settings before
running an installed provider. Plots, CSV and provenance are available in
**Results**. Use `kidepolku studio --offline` to prevent network lookups.
No calculation starts on opening the workspace.

Choose **Mode · General** beside the logo to focus on **Proteins**,
**Peptides**, **Molecular dynamics**, **Protein–ligand** or **Quantum
chemistry**. **All tools** brings back the full workspace. [Mode
guide](docs/STUDIO.md#choose-a-studio-mode)

Use **Import file** for XYZ (choose Å or nm), 3D MOL, SDF (choose a record)
or a single PDB residue. Keep explicit hydrogens and review the coordinates.
**Edit atom** moves one site on a separate copy. **Save XYZ** exports nm.
Local coordinates have no verified CID and support isolated studies only.
Install the optional Python calculator with `python -m pip install ".[rdkit,tblite]"`.
See the [engine checks and limits](docs/MOLECULAR_ENGINES.md), including
an orientation-sensitive xTB force check.

## Simulate a molecule from a database

In Studio, search for a name or a number and press **Simulate** beside the result. Or:

```bash
kidepolku prepare --pdb 1UBQ --study
kidepolku run 1UBQ.study
```

Kidepolku keeps the original record, lists every atom that it removed or added and every
choice that it made, and refuses what it cannot do truthfully.
[Guide](docs/PREPARATION.md) · [بالعربية](docs/PREPARATION_AR.md)

## Write a study once

```bash
kidepolku new simulation mine.study
kidepolku run mine.study --check
kidepolku translate mine.study
kidepolku run mine.study --engine all
```

Describe any mixture of molecules, or one molecule with its electronic method.
Kidepolku writes the native files of LAMMPS, OpenMM, GROMACS, PySCF, Psi4 or
NWChem, checks the starting energy or the electron and function counts, and
collects the results in one form. A method that an engine lacks is refused.
[The language](docs/KIDEPOLKU_LANGUAGE.md) ·
[بالعربية](docs/KIDEPOLKU_LANGUAGE_AR.md) ·
[validation](docs/LANGUAGE_VALIDATION.md)

## Reach every tool of every engine

```bash
kidepolku tools viscosity                                        # or: kidepolku tools لزوجة
kidepolku tool msd --on simulation-runs/001/LAMMPS -- -sel water_O
kidepolku tool pw.x -- -i silicon.in
```

The installed engines are asked for their own tools. GROMACS analyses run on the
result of any engine, and native lines can be written inside a study. Kidepolku
says clearly which results it checked and which it only passed on.
[All tools](docs/TOOLS.md) · [كل الأدوات](docs/TOOLS_AR.md)

In Studio open **Language** to write, check, translate and run the same text.
**العربية** turns the interface to Arabic.

## Run a simple fluid

```bash
kidepolku new fluid argon.study
kidepolku run argon.study --engine all
```

One short text file runs a liquid on LAMMPS, OpenMM and GROMACS, or a molecule
on a quantum engine. Studio reads and saves the same files under
**Engines → Simple fluid**.
[Words, results, Slurm and limits](docs/STUDY_FILES.md) ·
[use from another program](docs/API.md) ·
[بالعربية](docs/STUDY_FILES_AR.md)

The engines were compared with an independent Monte Carlo program in four
states. [Validation report](docs/MVP_VALIDATION.md)

## Analyze a trajectory

Open **Analyze** for a recorded 4 ps argon run. Move the cursor to inspect a
frame or an atom. Installed Studio also reads small LAMMPS dumps, thermo logs
and trusted mapped DCDs. Check RMSD, RMSF, pair distances, contact occupancy,
temperature, pressure and cell energies. Inspect radial distributions (RDF)
and all-origin mean square displacements (MSD). For **Self-diffusion**, use
independently seeded LAMMPS dumps, declare the lag range and review the
[fit and between-path interval](docs/STUDIO_ANALYSIS.md#self-diffusion-from-independent-paths).
Export the series as CSV and the
settings, file hashes and warnings as JSON. Read the
[input requirements and example](docs/STUDIO_ANALYSIS.md) before interpreting
a short or drifting series.

Try **Analyze → Data source → Ubiquitin · OpenMM example**. Play the 3D
Cα trace, inspect a residue contact map, follow the mass-weighted radius of
gyration and check a specific hydrogen bond. The 31 saved frames include
startup and span only 1.2 ps. [Generate and inspect your own mapped files](docs/STUDIO_ANALYSIS.md#inspect-a-protein).

**Explore 3D** opens an enlarged molecular model with space-filling and
ball-and-stick views. In **Analyze → Ubiquitin · OpenMM example**, the
**3D protein explorer** also shows a ribbon colored by frame-specific
DSSP assignments. Compare solvent-accessible area (SASA), secondary
structure, φ/ψ angles and automatically detected backbone hydrogen bonds.
The optional `mdtraj` extra is required for these new analyses on your
own [mapped protein trajectory](docs/STUDIO_ANALYSIS.md#protein-tools).

## Inspect a protein–ligand complex

Select **Analyze → BRD4 + JQ1 · 3MXF example** or open a single-chain
**Protein + ligand · PDB**. Inspect the surface, select a nearby residue
and export all heavy-atom pairs within your distance cutoff.
[Try the same example in Python](docs/STUDIO_ANALYSIS.md#protein-and-ligand-in-one-pdb).
The region is defined by the ligand already present in the coordinates.
This view measures deposited contacts. The separate docking workflow below generates predicted poses.

Use **Focus pair** for a close-up. The original 3MXF file has no hydrogen
coordinates. To [inspect hydrogen-bond geometry](docs/INTERACTIONS.md),
choose **Modelled H · pH 7** explicitly. Compare passing and failing angles
and export the measurements. The protein model was prepared without JQ1.

For a separate **protein-only** model, choose **Analyze → Prepare protein ·
PDB**. Review all exclusions and missing atoms before adding hydrogens.
[Preparation guide](docs/PROTEIN_PREPARATION.md) covers the optional
OpenMM dependency, the 3MXF example and PDB export. Select
**Simulate in water** to review the actual TIP3P box, salt and counterions
before running a short NVT and NPT check. In **Proteins → Protein in water**
explore eight recorded traces or run your own reviewed chain locally.
[OpenMM tools and limits](docs/OPENMM_TOOLS.md) ·
[Interactive Python example](examples/prepared_protein_in_water.py) ·
[Resume a trusted NPT checkpoint](docs/OPENMM_TOOLS.md#continue-a-saved-run).
Each completed prepared-chain block saves its own restart file. Keep the
whole folder and use the same OpenMM build and CPU hardware.
Choose **Protein stability** to inspect Cα RMSF, mass-weighted radius of
gyration, backbone hydrogen bonds and secondary structure. The recorded
example works offline. For your own [verified NPT folders](docs/OPENMM_TOOLS.md#protein-stability)
install the OpenMM and MDTraj extras. The plots describe the saved window
and cannot establish equilibrium.

For an isolated ligand, use **Analyze → Prepare ligand · 3D** with
the optional RDKit extra. Review the supplied graph and choose a form
explicitly. [Compare aspirin with its carboxylate](docs/LIGAND_PREPARATION.md)
and save a checked SDF and JSON. This does not predict the preferred
state at a given pH or position a ligand in a protein.

## Compare predicted ligand poses

Install `python -m pip install ".[docking]"` and open **Analyze → Dock ligand ·
Vina**. Review the rigid BRD4 site, redock JQ1 and compare each prediction
against the crystal ligand with **Crystal overlay**. For a different
compound start in **Prepare ligand · 3D** and choose **Dock in BRD4**.
[Known-site controls and limits](docs/DOCKING.md) explain the score,
symmetry-aware RMSD, inputs, runtime and why these scores cannot establish
binding affinity.

## Inspect the first motion of a docked complex

With the docking and pinned OpenFF extras, select **Simulate pose 1**,
review the charge model and choose **Run OpenMM**. See the ligand move
relative to BRD4 in explicit water and salt. The [startup example](docs/COMPLEX_MD.md)
records 21 frames over 0.2 ps. This checks preparation and initial motion.
It cannot establish binding, stability or equilibration.

Open **Protein–ligand → Ligand stability** to overlay the starting pose on
the moving molecule. Select a frame, switch seeds and compare motion of
the whole ligand with changes in its shape. Try the recorded example
offline or call [`md.ligand_stability()`](docs/COMPLEX_MD.md#ligand-stability)
on a saved OpenMM complex.

Open **Protein–ligand → Pocket dynamics** or call
[`md.pocket_dynamics()`](docs/POCKET_DYNAMICS.md). Follow the same
sites through time with ten measurements of flexibility, torsions,
distances, contacts and collective motion. Compare matching OpenMM
replicas by phase. The short recorded example checks geometry only.

In **Protein–ligand → Interaction map**, select a residue and follow a
pair of sites in 3D. The [OpenMM map](docs/COMPLEX_MD.md#interaction-map)
shows heavy contacts, hydrophobic candidates, hydrogen geometry, salt
bridge candidates and two aromatic geometries per saved phase. Try the
recorded BRD4–JQ1 startup offline or call `md.interactions()` on a verified
run with its original ligand SDF.

Choose **Protein–ligand → Water bridges** or call `md.water_bridges()`
to distinguish nearby water from [single-water bridge candidates](docs/COMPLEX_MD.md#water-bridges).
Inspect both hydrogen geometries in 3D and compare the same oxygen
with any water at the same pair of endpoints.

**Protein–ligand → Compare replicas** compares interactions from
independently seeded OpenMM startups or their matched NVT + NPT runs.
Use [`compare_interactions(*runs)`](docs/COMPLEX_MD.md#interaction-replicas)
on startup records to inspect per-run fractions, equal-weight means and
between-run uncertainty. Short samples cannot establish equilibrium.

Open **Equilibration & stability** in **Molecular dynamics** or
**Protein–ligand**. Explore recorded measurements offline. With MDTraj and
the local complex environment you can review a separate NVT → NPT run
from your saved startup. The [3 ps control](docs/COMPLEX_MD.md#check-equilibration-and-stability)
still showed drift in temperature, pressure and potential energy.

You can now [continue NPT](docs/COMPLEX_MD.md#resume-npt-in-separate-blocks)
in reviewed blocks and inspect box volume. The first extension starts new
random streams. Later blocks resume a compatible OpenMM checkpoint.
**Molecular dynamics** also [reads local measurements](docs/STUDIO_ANALYSIS.md#compare-engine-reports)
from labelled OpenMM state CSV, Kidepolku GROMACS cell XVG and LAMMPS
thermo logs. Check sample clocks before comparing results.

## Continue a study

Use [Projects](docs/STUDIO.md#organize-a-project) to keep molecular
structures, completed calculations and research notes together. Select a
molecule, open **Projects**, name the study and click **Create project**.
Choose **Add current molecule**. In a completed result, choose **Add to
project**, select the study and confirm with **Link run**.

For two linked RHF results, select **Run A** and **Run B**, then
[**Compare runs**](docs/STUDIO.md#compare-two-runs). Check energy and force
differences at a fixed geometry or compare harmonic wavenumbers by rank.
Students can try an interpretation question before exporting the table.

Start Studio in the same folder or point `--output` to your previous run
directory. **Results** lets you find a run by name, engine, method or ID
and reopen its plots and exports. Refreshing during a calculation reconnects
to the running Studio process. New runs include file checksums.
See [how recovery works](docs/STUDIO.md#reopen-local-results).

## Teach a small lab

Open **Classroom** in Studio to assign up to 30 variants of a protein,
quantum chemistry, molecular dynamics or liquid physics exercise. Learners
return a file with two calculations, an interpretation and a written
explanation. Review the reasoning and export individual feedback locally.
The [Classroom guide](docs/CLASSROOM.md) includes a ubiquitin example.

Use **Save draft** to pause a response and **Save review** to keep a
private copy of the class feedback. In installed Studio, the quantum
chemistry exercise can also [calculate water frequencies](docs/CLASSROOM.md#optional-live-water-lab)
with PySCF. Each basis requires an explicit review and launch.

## Practice without coding

Open **Learn** in Studio for five [practice questions](docs/LEARN.md) on
molecular geometry, units, IR spectra, time steps and correlated data.
Students can print worked feedback. An optional AI disclosure counts tasks
where the user reports help. The score is independent of disclosure.
Researchers can export a separate statement linked to a completed result.
Studio cannot detect undisclosed AI use or estimate authorship.

## Watch a molecule vibrate and calculate its infrared spectrum

Install the optional numerical tools and one provider. From a checkout
try water with PySCF, or add `rdkit` to open the same workflow in Studio.

```bash
python -m pip install ".[vibrations,pyscf]"
python examples/water_frequencies.py --engine pyscf
python examples/water_ir.py
```

[Optimization and frequencies](docs/VIBRATIONS.md) use the same model
throughout. The shared optimizer supports isolated neutral singlets with
2–12 atoms. Inspect imaginary modes and check basis and method sensitivity
before interpreting calculated wavenumbers.

[The infrared example](docs/INFRARED.md) compares compatible providers,
calculates integrated intensities in km/mol and saves an SVG stick spectrum.
In Studio select **Water**, **Optimize + IR spectrum** and **Compare engines**.
After the calculation, select a line and press **Play mode** to inspect
the atomic displacements. The display slows and magnifies the motion.

## Choose a calculation

Run `kidepolku doctor` to discover local providers. For a first example
without any engine, run `python examples/quantum_water.py --engine both --dry-run`
from a checkout after installing the core.

| Research task | English API | Engines |
| --- | --- | --- |
| [One solute in water, optional NaCl, NVT or NPT](docs/SOLUTION.md) | `compound.dissolve(...)` then `solution.simulate(...)` | OpenMM or GROMACS on CPU, OpenMM preparation |
| [Compare engines and calculate IR](docs/INFRARED.md) | `study.engines_for("infrared")` then `study.optimize(backend=PySCF()).infrared_spectrum()` | PySCF or Psi4 RHF, tblite GFN2, DFTB+ SCC-DFTB |
| [Optimize and calculate harmonic modes](docs/VIBRATIONS.md) | `optimized = study.optimize(backend=PySCF())` then `optimized.frequencies()` | PySCF or Psi4 RHF, tblite GFN1/GFN2, DFTB+ SCC-DFTB |
| [Geometry optimisation and semiempirical forces](docs/XTB.md) | `study.optimize(backend=XTB())` or `study.run(backend=XTB())` with GFN2-xTB | xTB |
| [GFN1-xTB or GFN2-xTB single point](docs/MOLECULAR_ENGINES.md) | `study.run(backend=TBLite())` | tblite |
| [Neutral PM7 heat of formation and forces](docs/MOLECULAR_ENGINES.md) | `study.run(backend=MOPAC())` | OpenMOPAC |
| [RHF energy and forces](docs/NATIVE_SINGLE_POINTS.md) | `study.run(backend=Psi4())` | Psi4 with STO-3G or 6-31G |
| [Neutral SCC-DFTB](docs/NATIVE_SINGLE_POINTS.md) | `study.run(backend=DFTBPlus())` | DFTB+ with external mio-1-1 files |
| [Small isolated PBE/PAW single point](docs/NATIVE_SINGLE_POINTS.md) | `study.run(backend=QuantumEspresso())` | Quantum ESPRESSO pw.x with pinned UPF files |
| [Experimental RHF input and gradient reader](docs/MOLECULAR_ENGINES.md) | `study.translate(backend=ORCA())` | ORCA 6, licensed separately, native run unverified |
| [Electronic energy and forces](docs/QUANTUM.md) | `Substance("water").quantum(method="RHF", basis="STO-3G", charge=0, multiplicity=1)` | PySCF, NWChem |
| [Isolated neutral PBE energy and forces](docs/CP2K.md) | `compound.quantum(confirm_cid=962, seed=42, method="PBE", basis="DZVP-MOLOPT-GTH", charge=0, multiplicity=1)` | CP2K |
| [Classical molecular energy and forces](docs/NAMED_STUDIES.md) | `Substance("ethanol").single_point(seed=42)` | OpenMM, LAMMPS, GROMACS |
| [Classical argon dynamics](docs/NAMED_STUDIES.md#dynamics-and-analysis) | `Substance("argon").dynamics(...)` | OpenMM, LAMMPS, GROMACS |

Use `study.run(backend=...)` for a single point. Dynamics also requires
`steps` or a physical `duration`. A quantum study accepts an explicit
[local geometry](docs/STUDIO.md#local-coordinates-and-editing), one of seven
local molecular names, or an explicitly confirmed PubChem structure.
Element and size limits depend on the selected model.
Both kinds of single point provide `result.energy`, `result.forces` and
`result.export_csv(path)`. Keep the model and its energy convention with the result.

## Which molecule do you mean?

[Review PubChem candidates](docs/COMPOUND_SEARCH.md) by title, IUPAC
name, formula, formal charge, InChIKey and CID. No simulation starts on
search. The optional offline HTML sheet includes local 2D structure
drawings with the RDKit extra. Search directly by molecular formula
to see different molecules together. Check the charge and isotope labels.
Select **Choose structure**, then **Save selection** and **Python**.
For meta-xylene, use `Ligand.from_selection("kidepolku-7929.json")`
with the same local cache. The browser never starts an engine.

```bash
kidepolku search --formula C8H10 --html isomers.html
kidepolku search xylene --details --html xylene.html
kidepolku search caffeine --exact
```

```python
from kidepolku import Ligand

hits = Ligand.search("caffeine")
print(hits)
compound = hits.choose(cid=2519)  # explicitly select the reviewed structure
```

## From a compound name to a water box

Install the optional `openff` profile and inspect the public record
before confirming the CID. This [exploratory example](docs/SOLUTION.md)
uses **one neutral solute**, rigid TIP3P water and Sage 2.2.1 with an
explicit choice of partial charges. The first run uses RDKit Gasteiger
charges and OpenMM. The last command requires local AmberTools, GROMACS
and the `mdanalysis` extra. Both runs include the initial transient.

```bash
python examples/solute_in_water.py caffeine
python examples/solute_in_water.py caffeine --offline --confirm-cid 2519
python examples/solute_in_water.py caffeine --offline --confirm-cid 2519 --charges AM1-BCC --engine GROMACS
```

Choose charges and engine independently. Both save the force field, time
series, trajectory and input hashes. OpenMM writes a mapped DCD. GROMACS
writes a TRR and TPR and checks endpoint energies and forces with OpenMM.
Use `--optimize` to start from a local xTB result.
Choose `--nacl-pairs 1` to add one salt pair or `--pressure-bar 1` to
request NPT. The [solution guide](docs/SOLUTION.md) explains counterions,
water RDF, hydrogen bonds and the limits of these short simulations.
Packing one solute at a chosen concentration does not measure solubility.

## From PubChem to an optimised structure

Install the optional RDKit profile and an external xTB executable.
[Inspect the identity before calculation](docs/XTB.md), then supply the
expected CID, charge and multiplicity. For example, neutral acetone
has CID 180. The starting geometry is generated locally by RDKit.

```python
from kidepolku import Ligand, XTB

compound = Ligand.from_pubchem("acetone")
print(compound.cid, compound.formula, compound.charge, compound.smiles)
study = compound.quantum(
    confirm_cid=180, charge=0, multiplicity=1, seed=42, method="GFN2-xTB"
)
result = study.optimize(backend=XTB())
print(result.energy_change, result.directory / "optimized.xyz")
```

[Try the command-line example](examples/pubchem_xtb.py) for separate
inspection and confirmation steps. The [xTB guide](docs/XTB.md) also
covers offline input and passing a relaxed geometry to PySCF or NWChem.

## From a name to a result

With the optional OpenFF profile installed, choose a local engine explicitly.

```python
from kidepolku import OpenMM, Substance

study = Substance("ethanol").single_point(seed=42)
print(study.parameters)
point = study.run(backend=OpenMM())
print(point.energy, point.forces[0])
```

The same study accepts `LAMMPS()` or `GROMACS()` with the native prerequisites.
The [installation and examples](docs/NAMED_STUDIES.md) cover ethanol and
(S)-butan-2-ol isolated energies and forces, plus argon NVE dynamics.
These are three specific classical records. Arbitrary names and liquid alcohol
dynamics remain unsupported.

## What works today

See the [local candidate checks](docs/CANDIDATE_VERIFICATION.md) and
[coverage by provider](docs/METHOD_COVERAGE_MATRIX.md) for exact fixtures
and limits. This is a development build. [The v1.0 release is on hold](docs/RELEASE_DECISION.md)
pending independent walkthroughs and field evidence.


| Study | Verified scope | Where to start |
| --- | --- | --- |
| Structure and topology | Explicit PDB alternate sites, a reversible record map and a four-site bonded audit | [Language guide](docs/LANGUAGE_GUIDE.md) |
| Trajectory and evidence | Trusted PDB/DCD mapping, unwrapping, fitting, geometric analyses, conditional diffusion, drift checks and equal-weight replicas | [Analysis examples](docs/LANGUAGE_GUIDE.md) |
| Controlled comparisons | Short GROMACS argon baths, same-build NVE continuation, two static restraints and a three-engine artifact check | [Controls](docs/CANDIDATE_VERIFICATION.md) |
| Isolated molecules | Mapped ethanol and (S)-butan-2-ol, seeded geometry, Sage with Gasteiger override, three engine energy and force checks | [Limits](docs/NAMED_STUDIES.md) |
| Classical argon | Inspect the cited Lennard-Jones preset, override a parameter or specify your own. Compare matched NVE trajectories in LAMMPS, OpenMM and GROMACS. Select an explicit [OpenMM NVT bath](docs/OPENMM_HANDOFF.md#argon-at-fixed-temperature) for a separate kinetic check. | [Preset](docs/PRESETS.md) · [Three-engine comparison](examples/compare_engines.py) |
| Feynman–Hibbs argon | LAMMPS tables for the second-order correction at a fixed NVT target | [FH2 checks](docs/FEYNMAN_HIBBS.md) |
| Neon at 30.26 K | Local LAMMPS checks for an M1 pair and an M3 trimer. M3 adds the external classical Ne₃ plugin to M1. | [M1](docs/NEON_M1.md) · [M3 and plugin requirements](docs/NEON_M3.md) |
| Public database records | Fetch, inspect and cache RCSB PDB, AlphaFold DB, UniProtKB and PubChem records | [Study guide](docs/LANGUAGE_GUIDE.md#optional--inspect-public-records) |
| Protein in water | Isolated prepared chains, optional Cα restraints during warmup, short NPT diagnostics on CPU | [OpenMM tools](docs/OPENMM_TOOLS.md) · [1UBQ control](docs/OPENMM.md) |

For small M1 and M3 systems, `simulation.sample_stress(every=5)` requests
[instantaneous pressure tensors in MPa](docs/NEON_STRESS.md) from LAMMPS.
The [independent pressure pilot](docs/NEON_PRESSURE.md) uses newly generated
starts at the article densities. The full pressure campaign and Green–Kubo
viscosity remain planned. Local and Slurm planning backends generate files only. Kidepolku
does not submit cluster jobs.

## Licence and attribution

Kidepolku’s own code uses the [Apache License 2.0](LICENSE).
The distribution also contains an unchanged [CC BY 4.0 neon table](src/kidepolku/data/ATTRIBUTION.md),
so the package metadata lists both licences. The [NOTICE](NOTICE) credits
the [Zenodo data and documentation](https://doi.org/10.5281/zenodo.22110423)
and explains database terms. The optional GPL-2.0-only Ne₃ plugin stays
external and is neither bundled nor relicensed.

## Start with the development version

Follow the [English language guide](docs/LANGUAGE_GUIDE.md) or [دليل اللغة بالعربية](docs/LANGUAGE_GUIDE_AR.md). Try `LennardJones.for_substance("argon")` and inspect its [parameters, source and overrides](docs/PRESETS.md). **Downloaded records require scientific review before simulation.** See the [examples, limits and planned integrations](docs/research/INTEGRATION_ROADMAP.md).

The candidate `0.3.0rc1` distinguishes the new APIs and recorded provenance from the 0.2.0 pilot. [Changes](CHANGELOG.md) See the [3A verification results](docs/MILESTONE_3A_VERIFICATION.md), [language study design](docs/research/LANGUAGE_USABILITY.md) and [researcher priorities](docs/research/RESEARCHER_PROBLEMS_AND_SOLUTIONS.md).

## Researcher pilot (0.2.0)

Start with the [researcher quick-start](docs/RESEARCHER_QUICKSTART.md). Facilitators can use the [15-session kit](docs/VALIDATION.md), [export and GitHub instructions](docs/EXPORT_AND_GITHUB.md) and [licence comparison](docs/LICENCE_OPTIONS.md). The seven files under `examples/validation/` intentionally stop on review findings. Keep all participant records outside this repository.

## Try it in a source checkout

Use Python 3.11 or newer. From the project root on Linux or macOS run

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
kidepolku --version
kidepolku check examples/water_check.py
python examples/water_check.py
```

The last command runs the complete water setup example. It prints checks, a draft and a batch template and replaces three files under `water-output/` in the current directory.

| File | What to inspect |
| --- | --- |
| `draft.md` | Methods, a nominal number density, the claim linked to R1 and a reference |
| `provenance.json` | Coordinates, charges, XYZ digest, settings, seed, versions, timestamps, evidence links and draft digest |
| `water.sbatch` | A four-node, two-hour template with the literal placeholder `project_XXXXXXX` and a print-only body |

**Only check trusted Python files.** The CLI executes top-level code using `runpy`, then calls `experiment.check()` if the variable exists, otherwise `simulation.check()`. Protect file writes with `if __name__ == "__main__":`. The CLI exits with 0 for OK or warnings, 1 for failed checks and 2 for usage or loading errors. Arbitrary Python can have side effects.

## The water example

Try this in a notebook or a Python prompt in the project root after installation.

```python
from kidepolku import Box, K, Molecule, NVT, Simulation, Slurm, System, e, fs, nm

water = Molecule.from_file("examples/water.xyz")
water = water.with_charges([-0.8476 * e, 0.4238 * e, 0.4238 * e])  # O, H, H
system = System(molecules=[water] * 1000, box=Box.cubic(3.1 * nm))
system = system.on_grid((10, 10, 10))
simulation = Simulation(
    system=system,
    ensemble=NVT(temperature=300 * K),
    timestep=1 * fs,
    seed=42,
)
print(system.inspect())
print(simulation.check())
plan = simulation.run(steps=100_000, backend=Slurm(nodes=4, time="02:00:00"))
print(plan.script)
```

Expect 1,000 molecules, 3,000 atoms, volume 29.791 nm³, net charge 0 e and a **number density** of about 33.567 molecules/nm³. This is simply 1,000 divided by 3.1³. The box is an input. It cannot tell us the equilibrium pressure or whether the water is liquid.

- A plain XYZ file supplies positions in angstroms by default. Override with `unit=nm` only if the file uses nanometres. Without charges the total is unknown. The bundled XYZ uses O, H, H order with explicit SPC/E-like charges in the example. `Molecule.water()` also supplies two bonds.
- Repeating `[water] * 1000` preserves identical coordinates. `on_grid` translates the first atom of each molecule to a distinct grid point. This ordered, identically oriented lattice is a geometry fixture. Real systems need appropriate packing, force fields, constraints, relaxation and equilibration.
- `simulation.run(steps=100)` selects `Local()`. Local and Slurm both return a `DryRun`. Use `plan.export_provenance("setup.json")` for setup alone. No CSC credentials or allocation details are needed. Do not submit the template.

## Catch mistakes

```python
from dataclasses import replace
from kidepolku import angstrom, ps, UnitError

print((1 * ps).to(fs))  # 1000 fs
print((10 * angstrom).to(nm))  # 1 nm
try:
    print(3 * nm + 2 * fs)
except UnitError as error:
    print(error)
print(replace(simulation, timestep=10 * fs, seed=None).check())
```

The last check warns about the step size and missing seed. Set `Simulation(..., min_distance=0.04 * nm)` to change the overlap screen. A report contains findings with a code, severity, message and suggested fix. Inspect `report.status` for the worst severity. `report.ok` means there are no blocking errors. Review warnings before proceeding.

## Connect a result to a claim

```python
from kidepolku import Experiment, Result

experiment = Experiment(
    question="What density does this box impose?",
    hypothesis="The nominal density is between 33 and 34 molecules per cubic nm.",
    simulation=simulation,
)
rho = system.inspect().density
density = Result("Input N/V", rho, 0 * rho.unit, "Exact conditional on fixed N and V.")
experiment.add_result(density)
experiment.add_claim(f"The specified number density is {rho}.", evidence=[density])
print(experiment.check())
print(experiment.to_paper_draft())
experiment.export_provenance("study.json", plan)
```

Zero here expresses a calculation conditional on specified inputs. For measured or sampled data provide a defensible absolute uncertainty in compatible units and describe the estimator. Missing uncertainty blocks research export. A draft can still be inspected for problems. A DOI check screens syntax only. A link to a result cannot establish that the claim follows logically.

## Run a Lennard-Jones study locally

The core package, input generator, parsers and water example require only Python 3.11+. Execution needs a trusted, CPU-capable LAMMPS executable with `lj/cut`, `fix nve`, `fix nvt` and custom dumps. Use an existing installation on PATH or pass `--executable /path/to/lmp`. The reference run used LAMMPS 22 Jul 2025 Update 4. On Linux x86-64 we tested a separate engine environment with these commands.

```bash
python -m venv ../lammps-env
../lammps-env/bin/python -m pip install lammps==2025.7.22.4.0 mpich==5.0.2
export PATH="$PATH:$(cd ../lammps-env/bin && pwd)"
export OMP_NUM_THREADS=1
lmp -h
```

Check which executable your shell selects. The extra MPI runtime is specific to that wheel installation. An existing site installation can use its own libraries.

```bash
# Generate files only, even without LAMMPS
python examples/lennard_jones_lammps.py --dry-run

# Run 20,000 NVT steps and include velocities and forces in the dump
python examples/lennard_jones_lammps.py --vectors

# Run 5,000 NVE steps and report sampled energy changes
python examples/lennard_jones_lammps.py --ensemble NVE --steps 5000
```

The example chooses a fresh `kidepolku-lammps-*` directory each time. Use `--output` to choose a new or empty directory. The old water example still produces only a plan. The CLI `check` command expects a module-level setup, so run the argument-driven LJ example with Python.

### The same setup from Python

```python
from kidepolku import (
    Atom,
    Box,
    K,
    LAMMPS,
    LennardJones,
    NVT,
    Simulation,
    System,
    e,
    fs,
    g_per_mol,
    kJ_per_mol,
    nm,
)

argon = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
system = System.from_atoms([argon] * 216, box=Box.cubic(2.2 * nm)).on_grid((6, 6, 6))
simulation = Simulation(
    system=system,
    ensemble=NVT(temperature=85 * K),
    timestep=2 * fs,
    seed=42,
    potential=LennardJones(
        epsilon=0.996 * kJ_per_mol,
        sigma=0.3405 * nm,
        cutoff=2.5 * 0.3405 * nm,
        shift=True,
    ),
)
backend = LAMMPS(executable="lmp", velocities=True, forces=True)
plan_lj = backend.prepare(simulation, steps=20_000)
print(plan_lj.directory)
```

The next call executes LAMMPS in another fresh directory with the same inputs.

```python
run = simulation.run(steps=20_000, backend=backend)
print(run.temperature)
print(run.pressure)
print(run.total_energy)
print(run.thermo[0].step, run.trajectory[0].positions[0])
```

`run.thermo` contains integer steps and quantities in K, Pa and kJ/mol. Energies refer to a mole of copies of the **entire cell**. Frames carry wrapped positions in nm, optional velocities in nm/ps and optional forces in kJ/(mol nm). To initialize velocities at 85 K without a bath use `NVE(initial_temperature=85 * K)`. NPT, mixtures, explicit charges other than zero, bonded molecules and variable cells are rejected. Only one monatomic species is supported. If charge is omitted the general checker warns that net charge is unknown. The LJ engine uses no electrostatics.

`in.lammps` and `system.data` are written before executable lookup. A missing executable raises a clear error with the directory. Successful runs retain `log.lammps`, `screen.txt`, `trajectory.dump` and their SHA-256 digests in `provenance.json`. Inspect the log for engine warnings. You can reopen a generated dump with `parse_dump(path, units="real")` and a generated log with `parse_thermo(path)`. For M3 logs pass `three_body=True` to read and verify the three energy components.

The default analysis discards steps through 20% of the requested run, then groups samples every 10 steps into consecutive blocks of 100 samples. At least five complete blocks and 50 samples in those blocks are required. The standard error is the sample standard deviation of block means divided by the square root of the block count. Short runs warn and leave uncertainty unset. The example writes a review draft and exports linked `study.json` only when the evidence passes checks.

**An [OK] check does not prove physical equilibration, model validity or independent blocks.** The lattice is an initial geometry. Inspect time histories, try longer blocks and repeat with independent seeds before using numerical results for research. See [the measured reference run and its limits](docs/LAMMPS_VERIFICATION.md).

## Development

```bash
python -m pip install -e '.[dev]'
python -m pytest -q
ruff format --check .
ruff check .
mypy
python -m build
bash -n water-output/water.sbatch
```

The core uses only the standard library. Real execution tests require their optional engines and any documented fixture opt-ins. The source distribution includes tests, docs and examples. A wheel installs the library and CLI.

## Feynman–Hibbs argon in LAMMPS

Use `FeynmanHibbsLennardJones.for_substance("argon", temperature=85*K, order=2)` with a matching NVT target. See the [order convention, table and checks](docs/FEYNMAN_HIBBS.md). Run `python examples/feynman_hibbs_argon.py` for six paired comparisons against the classical model. Only LAMMPS supports this correction.

## Matching an argon calculation across engines

Run [one script](examples/compare_engines.py) with local LAMMPS, OpenMM and GROMACS. [The shared NVE protocol](docs/GROMACS.md) uses the same initial velocities and shifted cutoff. It rejects incompatible models before running. [Numerical comparisons](docs/ENGINE_VERIFICATION.md) include all 101 sampled steps. Only the local execution adapters run dynamics.

## Optional protein example

Install with `python -m pip install '.[openmm]'`. Cache 1UBQ once while online.

```bash
python -c 'from kidepolku.bio import Protein; print(Protein.from_rcsb("1UBQ").inspect())'
```

Follow the [1UBQ review and run instructions](docs/OPENMM.md) before running the [protein example](examples/protein_in_water.py). It uses Amber14, TIP3P, PME and a short local NVT to NPT protocol on the CPU. Review the [verification log](docs/ENGINE_VERIFICATION.md) for measured results.

## Limits and next steps

The parsers target the format generated here and load the small run into memory. The package does not infer a force field, prepare arbitrary proteins, perform static unit inference or submit jobs. Incorrectly labeled inputs can pass dimension checks. Check physical scales independently.

Next, measure usability with researchers before expanding the model catalogue. Read the [starting audit](docs/AUDIT.md), [architecture](docs/ARCHITECTURE.md), [decisions](docs/DECISIONS.md), [validation protocol](docs/VALIDATION.md) and [current OpenMM limits](docs/OPENMM.md).
