# Kidepolku Studio

Studio is a local, single-user interface to the existing Kidepolku Python
profiles. Find a molecule, inspect a seeded 3D conformer, review the inputs
and launch an installed provider. The browser does not need extensions or a
remote rendering service.

## Find your way

The header has four pages: **Home**, **Search**, **Simulate** and **Results**. **More** holds the
workspace, the modes, the language editor, the tools, the engines, projects, lessons and the guide.

**Home** starts with the search field and the form that builds a mixture. **Search** puts
**Simulate** beside every record, see [the guide](PREPARATION.md). **Results** lists finished studies,
simple fluids and single calculations together. Docking, complex and peptide runs keep their own folders.

## Write a study in the language page

Open **More · Language editor** in the header. The text on the left is the study. It uses the
[Kidepolku language](KIDEPOLKU_LANGUAGE.md), the same as on the command line.

1. Pick **Start from an example**, or **Open study** for your own file. The line
   below the editor explains the word under the cursor.
2. **Check** lists the resolved molecules, the box, warnings and what each engine
   can express. A mistake names its line, and a button selects it.
3. **Show native files** translates without running. The table maps each word to
   its native line. Every file can be read and saved.
4. **Run study** is available after a check without errors. Changing the text
   needs a new check. **Stop** ends a run and keeps its files.
5. **Results** shows averages by engine, the starting energies against the
   reference, plots over all stages and the radial distribution. **Saved** opens
   earlier runs.

Studio reads input files only from its own folder. Use **Add file** for XYZ, SDF,
MOL, PDB or basis set files. Runs are saved in `kidepolku-runs/studies`.

## Use Studio in Arabic

**العربية** turns the page to Arabic and right to left. **English** turns it back.
The browser remembers the choice. The frame, the General workspace, the language
page, simple fluids, engines and the mode names are translated. The specialist
tools for proteins, docking, trajectories, projects, lessons and the classroom
still show English text inside. Checks, engine messages, units and study words
stay in English on purpose.

## Find a tool by engine

Open **More · Engines** in the header of your local Studio session, in any mode.
Search by engine name, select a provider and use **Setup** for its
requirements. The workspace **Engine** list follows the current study.
For example, the default single-point calculation lists electronic
structure engines. **Dynamics in water** lists OpenMM and GROMACS.
**Engine tools** beside the study controls opens the matching library entry.

**Detected** means that the running process can locate the provider.
A particular workflow can need extra libraries, parameters or a licence.
**Check again** refreshes discovery without starting a calculation. Restart
Studio after changing PATH or Python environments. Use **Python packages
in this session** to check versions. The static website preview cannot
inspect the local computer.

| Choose | Studio tools and limits |
| --- | --- |
| OpenMM | Inspect state CSVs, prepare a chain, review protein or solute water setups, test argon |
| GROMACS | Review and minimize a peptide in water, inspect NVT startup, analyze supported XVG, review a separate small-molecule water setup or test argon |
| LAMMPS | Inspect thermo logs, custom dumps or diffusion replicas, preview argon files or run the check with `lmp` |
| AutoDock Vina | Review the BRD4 example and prepare a ligand. Execution requires the docking environment |
| xTB, tblite, PySCF, Psi4, NWChem, CP2K, DFTB+, Quantum ESPRESSO, MOPAC, ORCA 6 | Open the supported study for the current compound. Only selected providers have optimization, harmonic or IR profiles. ORCA is experimental |

You can inspect supported energy files without their generating engine.
A PDB + DCD analysis also needs MDAnalysis and a trusted atom map.
Opening a preparation form does not install software or submit a job.
The available tools cover selected Kidepolku profiles. Native engines
provide additional commands outside Studio.

### Try a peptide in water

Open **Engines → GROMACS → Peptide in water**. You can do this in any
mode. The compound in the workspace stays unchanged. Select **View
recorded example** to explore 101 real Gly–Ala–Gly startup samples without
installing GROMACS. Change **Observable** to switch between temperature,
pressure, potential, kinetic and total energy. **Save CSV** exports all
five series. **Save report** includes settings and original file hashes.

1. Choose neutral Gly–Ala–Gly, positive Gly–Lys–Gly or **My local PDB**.
   Use one complete heavy-atom peptide with charged termini. Read the
   [input restrictions and protocol](GROMACS_PEPTIDE.md) first.
2. Select the cubic padding, extra salt pairs, target temperature, number
   of steps and seed. **Review setup** checks the chain locally. Expand the
   commands and individual files. **Save plan** includes coordinates.
3. For a live run use a thread-MPI build of GROMACS with `gmx` on PATH and
   the standard force-field and solvent files. Check `gmx --version` and
   restart Studio. The peptide tool needs no OpenFF, OpenMM or MDAnalysis.
   **Build & minimize** stops for review before dynamics.
4. Inspect the water and ion counts, net charge, potential and maximum force.
   **Start NVT** requests one short trajectory using the reviewed files.
   Keep the dialog open until it finishes. The local output folder appears
   in the dialog under `gromacs-peptide/` in the Studio output directory.
   Closing the dialog does not cancel a running process. Review tickets
   belong to the current session. Preserve the folder for later inspection.

This check cannot establish equilibrium or a stability trend. Its constrained
peptide series uses the dedicated chart here. The argon XVG reader assumes
a different number of degrees of freedom.

### Check the local dynamics engine

Choose **Run argon check** for a separate, fixed NVE startup calculation
using the setup in `examples/compare_engines.py`. It uses 216 Ar atoms
on a 6 × 6 × 6 grid in a 2.2 nm cube, shifted Lennard-Jones, seed 42,
shared initial velocities at 85 K and 100 steps of 1 fs. No thermostat
holds the temperature fixed. Compare the total energy change across
engines only for this identical protocol. A completed check establishes
neither equilibration nor support for another model.

**View input files** for GROMACS or LAMMPS generates text in a temporary
folder and allows individual downloads without starting a provider.
OpenMM builds its system at runtime. Completed checks live separately
from compound results in `engine-checks/<id>` inside the output folder.
**Save series CSV** exports all 101 samples with time in ps, temperature
in K, pressure in MPa and whole-cell energies in kJ/mol. **Save check
JSON** includes the CSV, engine version and native provenance hash.

### Simulate a simple fluid

Open **Engines → Simple fluid**. Choose argon, krypton, xenon or
methane, a density, a temperature and what to hold fixed. **Check study**
reviews the setup without running it. **Run study** starts the chosen engine,
or every installed one. You may close the panel or press **Stop**.

The result shows averages with errors, the largest difference between engines,
time series and the radial distribution. **Save study file** gives the same
study for Linux: `kidepolku run fluid.study`. Finished studies are listed under
**Saved studies** and kept in `fluids/<number>` inside the output folder.

### Windows

The [setup program](INSTALL.md#windows) installs Studio with LAMMPS, OpenMM,
xTB, MOPAC, TBLite and PySCF. The next section describes the older portable
archive, which has no engines.

### Windows portable OpenMM add-on

1. Extract the complete Windows x64 archive into a fresh writable folder.
   Open `Start Studio.cmd`. The engine library is available immediately.
2. To enable the OpenMM argon check, close Studio and run
   `Install OpenMM.cmd` in that folder. Confirm with **Y** to download
   the 13.2 MB [official OpenMM wheel](https://pypi.org/project/OpenMM/8.6.1/#files).
   For offline use put `openmm-8.6.1-cp314-cp314-win_amd64.whl` next to
   the installer before starting it. The installer checks the byte count
   and SHA-256 `291e40e9977e4c02c116d91d6dae586a8668135f3dece50a682c47b129b2cc8c`
   before extracting the package to `runtime/optional-openmm`. It refuses
   to overwrite an existing add-on and makes no changes to system Python.
3. Reopen Studio and select **Engines → OpenMM → Run argon check**.
   This optional package supplies OpenMM only. Protein preparation needs
   PDBFixer. For [small molecules in water](SOLUTION.md) launch Studio
   from the pinned scientific environment with OpenFF. This small-molecule GROMACS route
   also needs `gmx` and MDAnalysis. If GROMACS is installed inside WSL,
   run Studio inside that same environment.
4. To remove the add-on, close Studio and move only the
   `runtime/optional-openmm` directory out of the installation. Keep
   `kidepolku-runs` when upgrading or replacing Studio.

## Choose a Studio mode

Open **Mode · General** beside the logo. Each specialty shows the relevant
tools and examples in place. Switching never starts a calculation. **All
tools** restores the general workspace. Export an unsaved analysis before
switching. The current compound and saved runs remain available.

| Mode | Start here |
| --- | --- |
| General | All existing tools including projects, results, learning and classroom |
| Proteins | Rotate ubiquitin, inspect a pocket or prepare a PDB |
| Molecular dynamics | Inspect a trajectory, a log or diffusion replicas, or choose **Simulate in water** for a database compound |
| Peptides | Practice backbone angles on the explicitly labelled ubiquitin example, then open a peptide trajectory |
| Protein–ligand | Inspect BRD4, prepare a ligand, compare poses and run a complex |
| Quantum chemistry | Calculate energies, optimize geometry and inspect spectra |

The peptide tools use the existing single-chain analysis. Chain-specific
observables need a complete standard chain of 3–200 residues and the
trusted PDB, DCD and writer map with bonds and images. Backbone hydrogen
bond scans need explicit N–H sites. This mode does not build peptides.
The example is a protein, not a simulation of a free peptide.

**Remember my mode** saves only the mode name in local storage when
available. It is off by default and scoped to the current browser origin.
Starting Studio on a different port can give a new origin. This preference
does not store structures or files. The portable preview displays recorded
data only. To exercise navigation with Playwright, install the Studio CLI
and run `node tests/studio_modes.cjs` with Chromium available.

## Compare Vina poses

Install the optional docking extra and choose **Analyze → Dock ligand · Vina**.
Review the BRD4 and JQ1 assumptions and approve **Run Vina**. Compare pose
cards with **Crystal overlay**. The search runs locally on one CPU.
To use the SDF just prepared in this session choose **Dock in BRD4**
in the ligand preparation view. The [docking guide](DOCKING.md) covers
the known-site assumption, saved evidence and custom-ligand limits.

## Simulate a selected pose

Install the [complex environment](COMPLEX_MD.md). In a completed Vina
search select a pose, then **Simulate pose 1** (the number follows your
selection). Check the ligand form, charge method, mobile receptor and
settings. Tick the confirmation and select **Run OpenMM**. Keep the
panel open for the local calculation. **Back to poses** restores the
selected prediction. Studio retains the last four searches in this
session. Reopen older directories using Python.

**Play** advances the measured frames. Drag the time slider to inspect
the temperature, closest heavy pair, contact count and two RMSD traces.
Pick an atom for its system serial. **Samples CSV**, **Motion JSON** and
**Run details** export the table, fitted pocket and protocol. Keep the
full **complex-** directory beside the original **docking-** directory.
The DCD contains the solvent hidden in the view. These directories are
separate from Results. A recorded preview can replay one saved pose only.
Short startup motion cannot determine binding stability.

## Inspect protein–ligand interactions

Choose **Protein–ligand → Interaction map** or **General → Analyze →
Protein–ligand interaction map**. The first entry replays BRD4 and JQ1
offline. Select a recent simulation to inspect your own data. No
simulation starts when you open the map.

1. Choose one ensemble when the run contains both. The numbers on the
   class buttons count distinct atom pairs, hydrogen triples or ring
   pairs that pass at least once. Select a class to see its rule.
2. Select a residue on the left. Its percentage counts frames where
   **any** of its sites pass in that class. Select one site combination
   above the 3D view to read its own percentage. In the recorded
   **Hydrogen geometry** example try A:ASN99, then frame 8. The first
   triple fails there and the second passes.
3. The view starts at the first matching frame for each choice. Use
   **Play**, the slider or the timeline. Teal marks passes and the
   outlined square follows the displayed frame. Dashes connect the
   measured atoms or ring centroids. Drag or use arrow keys to rotate.
   The numerical readout remains available without WebGL.
4. Save the selected phase as **interactions CSV** or choose **Interaction
   JSON** for the whole report including all phases, rules, hashes and
   the small display subset. The CSV includes misses for every site
   combination with at least one match.

See the [interaction map rules](COMPLEX_MD.md#interaction-map) for
supported chemistry, system numbering and required input files.

## Inspect water bridges

Choose **Protein–ligand → Water bridges** or **General → Analyze →
Protein–ligand water bridges**. Two recordings work offline. In
installed Studio you can also select a compatible solvated complex
run from the current session. Opening the tool reads saved samples.

1. Start with **BRD4 · JQ1 · recorded NVT + NPT** and select **NPT**.
   The first match is frame 14. The blue oxygen belongs to water
   #14744. Green sites mark the protein and ligand endpoints. Drag
   to rotate, pick an atom to read its serial or use the slider.
   Step back to frame 13. Both distances are short, but the angle at
   the ligand-side hydrogen is only 131.7° and the bridge fails.
2. Compare **Selected H path**, **Same water** and **Any water**.
   The last two timelines allow a hydrogen switch or a replacement
   water respectively, while keeping both endpoint atoms fixed.
   Each mark counts one saved frame. Dashes measure distances even
   when the geometry fails. Numbers work without WebGL.
3. Choose **Pocket waters** and #14744. Its nearest neighbours can
   change. It is close to both partners in 79 of 100 samples and
   bridges them in 22. Switch to NVT for a window with nearby waters
   and no bridge matches.
4. **Pocket waters CSV** and **Bridge paths CSV** include all frames
   of the selected phase for each water or path seen at least once.
   **Water JSON** includes both phases when present, atom identities,
   geometry, display coordinates, rules and hashes.

See the [screening rules and limits](COMPLEX_MD.md#water-bridges)
before interpreting these short, correlated samples.

## Compare interaction replicas

Open **Protein–ligand → Compare replicas** or **General → Analyze →
Protein–ligand interaction replicas**. The first entry works offline.
Select NVT or NPT, a class and a residue. Choose **Any residue** to
count frames with at least one match anywhere. Use the site menu for a
specific atom pair, donor–H–acceptor triple or ring pair. In **Water
bridges**, sites refer to two solute endpoints. Water identity is local
to each preparation.

To compare your own trajectories in installed Studio, follow these steps.

1. Use **Dock and simulate** once. Choose **Simulate pose** for one
   reviewed pose. Keep its search result. Set **Startup seed** to 42,
   review the setup, confirm and run. Use **Back to poses** and repeat
   on the same pose with seeds 142 and 242. After editing a seed choose
   **Review new seed** before confirming. The Vina search seed is separate.
2. Optionally select each startup under **Equilibration & stability**.
   Review a separate conditioning run for each, for example seeds 84,
   184 and 284. Studio uses 500 NVT and 2,500 NPT steps here. The shorter
   recorded comparison uses the [Python settings](COMPLEX_MD.md#interaction-replicas).
3. In **Compare replicas** choose **My session runs**. Select just the
   startups or just the corresponding NVT + NPT runs. Click **Compare
   selected runs**. This reads saved data and starts no simulation.
   Studio remembers eight recent runs, including parent startups. If
   a parent has left the session, reopen the saved folders in Python.
4. Teal marks a passing frame. SEM is the standard error across replica
   fractions, shown in percentage points. The phase CSV exports fractions
   on the 0–1 scale. **Replica JSON** includes the other phases, local
   frame indices, seeds, protocol and hashes. The approximate 95% interval
   can extend outside the physical range. No observed spread leaves the
   interval unresolved. A short series cannot establish equilibrium.

## Inspect ligand motion

Open **Protein–ligand → Ligand stability** or **General → Analyze →
Ligand stability**. The first entry opens a recorded BRD4–JQ1 comparison.
The three curves follow separate OpenMM runs. Each starts from its own
reference. For the [recorded protocol](COMPLEX_MD.md#ligand-stability),
the NPT clock starts after NVT. Switching phases keeps the same origin.

1. Select **Pose RMSD**, **Centroid shift**, **Rotation** or **Shape RMSD**.
   The four readings follow the current frame. The summary below the
   graph averages over the selected phase. Select a seed to follow its curve.
2. Press **Play**, scrub the timeline or click the graph. The current
   ligand has gold carbons. Toggle **Step zero** for the mint reference
   and **Pocket** for nearby residues in blue. Drag or use arrow keys to
   rotate and click a current atom to read its identity. The graph and
   measurements also work without WebGL.
3. In installed Studio choose **My session runs**. Pick one startup or
   one NVT + NPT run and press **Analyze ligand motion**. To compare
   independent runs, follow [the replica setup](#compare-interaction-replicas).
   Keep the parents available and select only the same stage from each run.
   This reads saved files. A single run has no between-run uncertainty.
4. Save the selected phase for every seed with **NPT ligand CSV** or
   **NVT ligand CSV**. **Ligand JSON** includes all phases, geometry,
   settings and file digests. The short example cannot establish affinity,
   residence time or equilibration.

## Inspect pocket dynamics

Open **Protein–ligand → Pocket dynamics** or **General → Analyze →
Pocket dynamics**. Choose one of the [ten measurements](POCKET_DYNAMICS.md).
Select a residue or pair in **Pocket sites** or click a row in the
summary table. The view highlights the active sites in blue. Toggle
**Step zero** for their initial positions or **Neighbours** to hide
the other residues. The ligand has gold carbons.

The current reading follows the frame slider. The summary describes the
whole selected phase. Select a seed to see its trace. Correlation is a
phase statistic, so it has no frame reading. A dash indicates a missing
or inapplicable value. See the measurement details below the table.

In **My session runs** select one run or follow the
[replica setup](#compare-interaction-replicas) for multiple runs, then
choose **Analyze pocket dynamics**. Export all ten measurements for the
selected phase as CSV. Phase statistics repeat alongside frame values
where available. Fractions use the 0–1 scale. **Pocket JSON** also
includes the selection, full comparison, methods and source digests.

## Inspect equilibration and stability

In **Molecular dynamics** or **Protein–ligand**, choose **Equilibration &
stability**. In **General** the same tool is under **Analyze → Data source**.
Select the recorded startup or the two-phase BRD4 example. Opening either
is free of engine calls. The startup has no pressure samples.

1. Choose **NVT** or **NPT**. Each has its own sample count, clock range
   and pressure treatment. Compare the half means before relying on an average.
2. Select temperature, pressure where measured, potential energy or RMSD.
   Move the slider to read one observation. Check the warnings below the plot.
3. Choose **Cα fluctuations · RMSF**, **Contact persistence** or **Hydrogen
   bond geometry** to inspect individual sites. Percentages count saved
   frames of this phase. They do not measure bond lifetimes.
4. Save the selected phase as **CSV** or **Stability JSON** for the full
   report with site labels, hit frames, diagnostics and hashes.

For your own data install [the local environment](COMPLEX_MD.md#run-locally)
including MDTraj. Follow **Simulate pose** with **Equilibration & stability**
or pick a recent run in **Complex run**. Studio keeps the latest eight
complex entries in this session. On a local startup, choose **Review
equilibration** and read the settings. Tick the approval only if appropriate,
then select **Run NVT + NPT** and keep the view open. The new directory is
separate. Keep both directories. This action is unavailable on the recorded
examples. Reopen older trusted directories from Python.

For a completed local NPT stage, enter the additional steps, sampling
stride and seed, choose **Review NPT extension** and check the clock and
targets. Approve only after review, then choose **Run NPT block**. Next
time use **Review checkpoint restart**. The seed disappears and the
stride is locked. Editing a setting invalidates the approval. Keep the
same CPU environment. See [the restart contract](COMPLEX_MD.md#resume-npt-in-separate-blocks).
To explore without computing, select either recorded BRD4 NPT block
and **Box volume**. Only new observations appear after each restart.

## Analyze a trajectory or log

Open **Analyze** and change **Observable** to explore the recorded argon
example without running an engine. **RDF** and **MSD** use the 216-site
example. **Self-diffusion** uses a separate set of five 125-site paths.
Choose a local file format in **Data
source** for your own data. **Analyze files** reads those bytes in a temporary
directory on this computer. Download the CSV and JSON before changing the
inputs or closing the dialog. The analysis does not create a project or a
run record. See [trajectory analysis](STUDIO_ANALYSIS.md) for selections,
image flags, time conventions, diagnostics and the input size limits.

Under **Molecular dynamics**, choose **LAMMPS log**, **OpenMM state CSV**
or **GROMACS energy**. Select a quantity present in the file. For GROMACS
also enter the atom count and timestep from the run. Leave **Leading
samples to discard** at zero to include startup or enter a count after
checking the original clock. The chart and CSV use the retained times.
**Analysis JSON** records the source hash, counts, units and diagnostics.
See [supported reports and a matched example](STUDIO_ANALYSIS.md#compare-engine-reports).

For a protein, select **Ubiquitin · OpenMM example** under **Data source**.
Use **Play** or step through the 76 Cα positions, then choose a contact,
a mass-weighted size or one explicitly assigned hydrogen bond under
**Observable**. The [protein walkthrough](STUDIO_ANALYSIS.md#inspect-a-protein)
explains the required topology evidence. The 3D viewer also accepts a
LAMMPS custom dump as points identified by atom ID.

### Explore 3D

Select **Explore 3D** in the molecule workspace. **Space fill** shows the
overlap of van der Waals spheres. **Ball & stick** shows the supplied
connectivity, including estimated links for some local files. Use the
original 2D view for bond orders and the original 3D view for measurements.
Neither camera orientation nor the hydrogen visibility switch changes any
calculation. Click a site to identify it. Use **Fit** to recenter.

Under **Analyze → Ubiquitin · OpenMM example**, use **3D protein explorer**,
**Expand** and **Play**. The ribbon color follows the simplified DSSP call
for that residue and frame. Select **Restore** to return to the analysis
menu. Choose the companion [protein tools](STUDIO_ANALYSIS.md#protein-tools)
under **Observable**. The original Cα path remains available as **3D
trajectory viewer** with measurements on the saved coordinates.

We reviewed [Chemview](https://chemview.readthedocs.io/en/latest/) for its
notebook interface, [NGL](https://nglviewer.org/ngl/api/manual/molecular-representations.html)
for alternate representations, and [Mol*](https://molstar.org/viewer-docs/)
for its structure viewer. [3Dmol.js](https://3dmol.org/) supports direct
atom records and per-frame ribbon assignments in the local browser. Its
standalone build fits the existing offline page and needs no hosted service.
Studio supplies the bonds and converts nm to Å only in the display adapter.
No coordinates are sent to a viewing service. WebGL is needed for the
enlarged representations. If unavailable, the local canvas viewer shows
the molecule or a Cα guide trace. The public website's educational model
is separate from these saved simulation frames.

### Inspect a binding site

In **Analyze**, choose **BRD4 + JQ1 · 3MXF example** and **Expand**.
Choose **Surface** for a close-up and **Protein** for the whole complex.
Switch to **Pocket** and select a residue. Change the cutoff to see which
contacts remain. Open **Contact map** to pick the nearest atom pair for
a residue and ligand atom. Use **Restore** to change the source.
[Read the PDB requirements, checks and limits](STUDIO_ANALYSIS.md#protein-and-ligand-in-one-pdb).

Filter by **N/O pairs** or **C–C pairs**. Select **Focus pair** to orient
the view along the selected contact in the image plane. The original 3MXF
file has no H positions. For a separate model, choose **Hydrogen source →
Modelled H · pH 7**, then **H-bond candidates**. Select HD21 and HD22 in
turn. **Geometry CSV** includes all tested hydrogens for visible pairs,
including those that fail. [How to interpret these angles](INTERACTIONS.md).

**Surface** also works in **Explore 3D** and the **3D protein explorer**.
For a trajectory, select a frame before switching to the surface. Playback
pauses while that snapshot is displayed. The mesh follows the visible
atoms, including the hydrogen toggle, and requires WebGL. Use structures
with at most 4,000 visible atoms and at most 12 nm span along each axis.
For measured solvent-accessible area use the separate SASA analysis.

### Prepare a protein

Choose **Analyze → Prepare protein · PDB** to review one isolated chain
with PDBFixer. Compare deposited and modelled sites at a chosen pH and
save the protein PDB and JSON. This removes ligands, waters and ions.
Read the [supported inputs and assumptions](PROTEIN_PREPARATION.md).

### Protein in water

Use **Proteins → Protein in water** or **Analyze → Protein in water ·
OpenMM**. **BRD4 · recorded run** opens the initial 100 NPT frames for
the isolated chain. Two continuations add 100 and 200 frames.
Inspect **NPT measurement** and the two half means, then choose
**Export NPT CSV** or **Run JSON**. The recording works offline.

For a new local run choose **Prepare a protein**. After preparing a chain
choose **Simulate in water**. Set solvent, targets, timing and optional
**Restrain Cα during warmup**. **Review water box** packs and checks the
model. Inspect the ions and settings before approving **Run OpenMM**.
Keep this view open. The output folder contains the full trajectory and
native XML. Review [the limits](OPENMM_TOOLS.md) before interpretation.

#### Continue an isolated protein

After a local run, **Saved in this session** lists the eight most recent
prepared-chain runs. Choose **Saved NPT block**, enter **Extra NPT steps**
and select **Review continuation**. Inspect the folder, duration and
clock. Confirm and select **Resume OpenMM**. Changing the step count
requires a new review. A failed continuation leaves the source folder
intact. Each chart and download covers only the selected block. Use
[Python](OPENMM_TOOLS.md#continue-a-saved-run) for older trusted folders
and statistics across consecutive blocks.

In the recorded BRD4 view, switch **Recorded NPT block** to compare
the three saved segments. These measurements contain no native checkpoint.

#### Inspect protein stability

In **Protein in water**, choose a recording or a completed local NPT
block. Select **Protein stability** and use **Structural measurement**.
Local analysis checks the saved files and reads the trajectory on demand.
It requires the OpenMM and MDTraj extras. It runs no new dynamics.

1. **Cα fluctuations · RMSF** opens at the largest value. Use the slider
   or click a bar to see a residue and its fluctuation in nm.
2. **Radius of gyration** shows the protein size over time. Compare the
   two half means and read any warnings before using a corrected SEM.
3. **Backbone hydrogen bonds** counts qualifying N–H···O triples. If
   any occur, choose a triple. The strip shows when it was present.
   The cursor reads its state at the selected step.
4. **Secondary structure · DSSP** colors residues by helix, extended
   or other. Select a residue and frame for the assignment in words.

Use **Residues CSV** for RMSF and DSSP totals, **Frames CSV** for the
clock, radius, bond counts and DSSP per frame, or **Stability JSON**
for these values, triple identities, occupied frames, methods and hashes.
**NPT measurements** returns to the thermodynamic plots. Each Studio
view covers the selected block. [Python](OPENMM_TOOLS.md#protein-stability)
can use one fit across several consecutive blocks.

### Prepare a ligand

Select **Analyze → Prepare ligand · 3D** for the aspirin example or open
**Prepare ligand** in a PubChem compound's details. In installed Studio,
**My SMILES** accepts a local graph. Review the form and charge, select a
card and confirm before generation. Change the seed or source to start a
new review. [Save the SDF with its JSON](LIGAND_PREPARATION.md). The
workspace geometry and neutral calculation limits remain unchanged.

## Teach with Classroom

Choose **Classroom → Create** to set up a lab. Share the downloaded assignment
and a variant number with each learner. Learners use **Solve** on their own
device. **Review** reads returned files, checks numerical work and lets you
write printable feedback. Save your work before reloading. See the
[Classroom guide](CLASSROOM.md) for data sources, examples and privacy.

## Learn and report assistance

Open **Learn** to practice five simulation decisions with a fixed water
structure, a spectrum and a short case study. No simulation engine runs.
The practice report offers worked explanations and an optional disclosure.
A separate **AI disclosure** on each completed result links a voluntary
statement to the downloaded result. See the [teaching guide](LEARN.md)
for the scoring, privacy and limitations of these local reports.

## Start a session

Use Python 3.11 or newer in a fresh virtual environment. From a checkout run

```bash
python -m pip install ".[rdkit]"
kidepolku doctor
kidepolku studio
```

Open the **complete private link** printed in the terminal on that computer.
Keep the terminal open. Stop with Ctrl+C. Active calculations are allowed
to finish. The default output folder is `kidepolku-runs`. For a fully local
session with a specific cache, use

```bash
kidepolku studio --offline --cache-dir cache --output studies
```

The service binds only to IPv4 loopback on a free port by default.
`--port 8765` requests a fixed local port. The fragment in the link holds
an ephemeral session token. Do not share the link, forward the port or
expose the service publicly. Browser requests cannot provide provider
executables, commands, input scripts or server paths. Use a trusted local
environment. The interface does not manage accounts or submit cluster jobs.

## Search online across databases

Open **Search online** in General, Proteins, Peptides or Protein–ligand.
The installed app needs internet access for discovery. The offline session
and the standalone preview omit this button. Opening the dialog starts
with a blank query. It never imports text from your local files or history.

**Use only public names in this dialog.** After a short pause while you
type, Studio sends names to the selected services. **All** uses PubChem,
UniProtKB and PDBe. Protein, peptide and structure lookups start at two
characters. PubChem offers live suggestions for simple names starting at
three characters alongside local spelling hints. Press Enter or click
**Search** to request the actual PubChem records even if a suggestion is
missing. In **Compounds**, formula and SMILES are submitted only on
Search or Enter. Each results panel has its own pages and errors.

| Choose | Try | What you can inspect |
| --- | --- | --- |
| All | `insulin` | Separate chemical, protein, annotated peptide and PDB hits. A shared word does not establish identity. |
| Compounds | `methane`, or Formula `C2H6O` | Select a PubChem CID to open it in the molecule workspace. Opening a compound from a specialist workspace switches to General and closes that analysis. Export unsaved analysis first. |
| Proteins | `insulin` or `P01308` | Inspect the organism, accession, canonical sequence and linked PDB IDs. Keyword matches can include related proteins. |
| Peptides | `oxytocin` or `P01178` | Inspect parent entries carrying UniProt Peptide annotations. **Save FASTA** on the desired fragment uses the annotated positions only. |
| PDB structures | `ubiquitin` or `1UBQ` | Search PDBe and open a supported four-character entry from RCSB PDB. Use **Ribbon**, **Sticks**, **Fit** or **Save PDB**. |

UniProt positions start at 1 and include both endpoints. For human
oxytocin the annotation on P01178 spans 20–28, giving nine residues
from the 125-residue precursor. The count shown in Peptides is the
number of matching parent entries. A parent can have several annotations.
The FASTA fragment is an unmodified subsequence. It cannot represent
disulfides, terminal chemistry or other processing. Uncertain intervals
have no fragment export. Some synthetic peptides and small molecules
are only discoverable by chemical name in PubChem.

**Try AlphaFold model** requests a prediction for the parent accession.
Mean Cα pLDDT is a confidence score. Linked experimental structures may
cover only part of the parent or include other molecules. Review chain
coverage before interpreting a hit. The local 3D viewer requires WebGL,
uses the first model and limits previews to 50,000 coordinate records.
The original PDB file remains available when rendering fails. Legacy PDB
format and the existing AlphaFold monomer checks apply. For mmCIF-only
records, follow the source link. No structure is automatically prepared
for simulation, and molecular engines are unnecessary for searching.

Discovery pages are transient. Selected UniProt, PDB and AlphaFold data
use the existing verified file cache. Expand **Source, retrieval time
and SHA-256** for the selected files. Reopening an ID can reuse an earlier
download. Counts and available records can change at the source.
See [PubChem](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest),
[UniProt](https://www.uniprot.org/help/api_queries),
[PDBe](https://www.ebi.ac.uk/pdbe/search/),
[RCSB PDB](https://www.rcsb.org/) and
[AlphaFold DB](https://alphafold.ebi.ac.uk/).

## From search to review

1. Studio opens with caffeine labelled as a saved example. Six examples
   work without internet. No network request or provider run is triggered
   by opening the workspace. On smaller screens switch between **Compounds**,
   **Structure** and **Calculate**.
2. In **Compounds**, start typing in **Name** (try `me`), **Formula**
   (`CH`) or **SMILES** (`CC`). Click a suggestion or use the arrow keys
   and Enter. Escape closes the list. You can always submit your own
   query, including a compound missing from the suggestions.
   The installed app offers local spelling hints from the first character.
   **Send prefixes to PubChem** is off by default. Turning it on sends
   simple public name prefixes of 3–40 characters after a short typing
   pause. Neither formulas nor SMILES are sent as you type. The standalone
   six-example preview has no live search.

   On page one Studio also checks the six saved examples and up to 48
   recently opened records or local geometries in the current tab. Local
   matches appear while the provider responds and stay available on failure.
   The installed **Search online** compound panel also shows these matches
   after submission. Local matching uses titles or IUPAC names, the exact
   formula string or the exact SMILES text. Two different record handles
   share one row only when CID, InChIKey, SMILES, formula and charge agree.
   Local 3D models stay separate. A public count refers to the provider.
   Server handles can expire. Save important models in **Projects**.

   **Local only** at the bottom of **Compounds** switches off live prefix
   suggestions and public lookups for that field. It searches examples and
   recent items without querying the disk cache. The separate **Search
   online** window still sends public queries. Start with `--offline` to
   prevent network access throughout the session.

   Submitting a search or picking a suggestion may send the query and CIDs to
   [PubChem](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest). Keep
   confidential structures offline. **Match complete name** starts checked
   and includes synonyms. Clear it to search related names. For example,
   `methane` gives a much narrower search than a word search including
   names that contain methane. Select a row explicitly. A formula can
   return several structures, such as ethanol and dimethyl ether for
   `C2H6O`. The search alone never replaces your
   current molecule. Check the title, formula, charge, CID, IUPAC name,
   SMILES and InChIKey in the information panel.
3. Switch between the 2D drawing and 3D ball-and-stick view. The 3D sticks
   indicate connectivity only. Drag or use arrow keys to rotate, scroll or
   pinch to zoom. Use **Atom list** or select atoms directly. Two atoms give
   distance in nm. Three give the angle in degrees at the second atom.
   A fourth selection starts over. Clicking an already selected atom removes
   it. Labels are element plus one-based site ID in the prepared structure,
   including hydrogens.
4. Choose the study, engine and explicit settings. **Review calculation**
   checks the CID when applicable, geometry hash and model. Inspect the Python request
   and, for electronic calculations, the engine input. The reviewed seed
   and molecular identity determine the coordinates. Rotation, zoom,
   hydrogen visibility and atom selection do not alter a calculation.
   All runs use the whole molecule. Confirm spin, protonation, stereochemistry,
   model suitability and available compute resources before continuing.
5. **Run calculation** launches one real job on this machine. Each reviewed
   request can start once. One calculation runs at a time per session.
   Closing the dialog does not stop the job. Use **Results** to check
   progress or download CSV and JSON. Keep the output directory.

## Choose the starting geometry and the environment

Open **Ethanol** in the **General** workspace. The two choices in
**Simulation setup** answer different questions.

1. **Pre-optimization** controls the starting coordinates. **None** keeps
   the seeded 3D conformer. **MMFF94 · in vacuum** relaxes the solute
   locally before the study. Switch back to **None** with the same seed
   to recover the original coordinates. For a local copy, Studio uses the
   displayed coordinates. Choose its preparation when building the copy.
2. Select the study and its environment.

| Research question | Studio settings | What happens |
| --- | --- | --- |
| Energy at the displayed geometry | **Single-point energy**, **Solvent → None** | Gas-phase calculation at fixed nuclei |
| Energy or relaxation in an implicit liquid | **Single-point energy** or **Geometry optimization**, **Solvent → Water · ALPB** or another listed liquid | Native [xTB](XTB.md) models the solvent at 298.15 K. No solvent atoms are added. |
| Motion of individual water molecules around the solute | **Dynamics in water**, **OpenMM** or **GROMACS** | [Explicit TIP3P water](SOLUTION.md) with a separate minimization of the packed box, even when solute pre-optimization is off |

**Geometry optimization** changes coordinates during the study, independently
of pre-optimization. To compare solvent models at identical coordinates,
keep the same starting geometry and use single points. Clear the implicit
solvent before choosing a different electronic engine or a spectrum.
Review the preparation, environment and engine input before running.
Results retain the study settings. If a box minimization pass hits its
iteration cap, check the warning before interpreting the trajectory.

## Molecular preparation

From **General** open **Molecular preparation** in **Simulation setup**.
Use this when the form or salt content matters. No calculation runs
until you approve the reviewed system.

1. Choose the active PubChem record, a built-in example or **Local SMILES**.
   The input is a molecular graph. A new conformer is built from the seed.
   Existing local XYZ coordinates and edits stay separate.
2. Try **Acetic acid · example**. Click **Show forms** and choose
   **Carboxylate** (−1 e) and **Na⁺**. For **Carboxylic acid** (0 e),
   select **None**. The formula, hydrogens and formal charge follow the
   chosen structure. **Reference pH** is optional context only. Each run
   uses one fixed form. Check the chemical identity and its suitability
   independently. A generated form has no new verified database ID.
3. Choose optional vacuum MMFF94 pre-optimization, Sage release and charge
   override. Use Gasteiger for a charged solute. AM1-BCC requires a neutral
   solute and AmberTools. Set **Solute** to 0.1 mol/L, density to
   1 g/cm³, **NaCl pairs** to 1 and **Periodic box** to **Orthorhombic**.
   With acetate this gives two Na⁺ and one Cl⁻, including the counterion.
4. Choose **NVT**, 300 K and 0.1 ps for a startup check. The **Cubic**
   choice also supports isotropic NPT. Studio takes 1 fs steps, samples
   every 50 fs and accepts 0.05–10 ps in whole sampling intervals.
   **Review system** shows the starting solute in 3D, its XYZ in nm,
   initial box lengths, salt and charge accounting, and a Python request.
   Water packing and box minimization happen during execution. Check
   the actual water count, temperature and minimization status in **Results**.
5. **Save protocol** downloads a versioned settings file. **Load protocol**
   checks its SHA-256 and restores the water, charge method, reference pH
   and pre-optimization settings. Reselect the molecular form and
   counterion. Check the source, seed and dynamics separately each time.

The portable Studio can review and save a protocol without a dynamics
engine. See [explicit water](SOLUTION.md#reuse-a-water-preparation)
for the supported chemical scope, engine environment and test limits.

## Prepare a local 3D model

1. In installed Studio search **Name** for `terfenadine` and select
   [PubChem CID 5405](https://pubchem.ncbi.nlm.nih.gov/compound/5405).
   Inspect the 2D structure. This record leaves one tetrahedral site open.
   Use **Prepare 3D** and choose **Site 9 R** or **Site 9 S** explicitly.
   Site numbers follow the new local model. Neither option identifies the
   stereochemistry of a physical sample. Retain the parent record to try
   another choice. For a fully specified example try ethanol.
2. Select **3D only · no pre-optimization** (default), **MMFF94 energy
   only · fixed atoms** or **Pre-optimize · MMFF94 in vacuum** and click
   **Build 3D model**. RDKit builds one ETKDGv3
   conformer with explicit H using the displayed seed. Optional MMFF94
   molecular mechanics runs locally without xTB. Energies convert from
   kcal/mol to kJ/mol by multiplying by 4.184. Missing parameters and
   failure to converge within 1,000 iterations stop the selected operation.
   Different starting conformations can reach different minima. These
   energies cannot identify an isomer, equilibrium population or affinity.
3. Use **Explore 3D** or **Model & SDF**. The latter shows the local
   energy when calculated and exports a checked SDF (Å, rounded coordinates)
   and a JSON record (full coordinates in nm, parent hashes, chosen SMILES,
   seed, method, geometry and SDF hashes). Studio rereads the SDF to check
   atom order, charges, bonds, distance-based connectivity and stereo.
   Save it in **Projects** to reopen the same geometry, especially above
   the 64-atom file import limit. An atom edit creates a new copy. The
   parent's SDF and energy describe the original coordinates only.
4. Review the electronic calculation separately. The local geometry carries
   a parent reference, with no verified CID of its own. The quick **Dynamics in water**
   workflow requires a suitable original record. **Molecular preparation**
   can start from an explicit local SMILES. For 65–96 atoms including H the
   external options are GFN2-xTB energy and optimization in vacuum or
   implicit solvent with `xtb` on PATH. The other provider limits below
   remain in force.

This route accepts one neutral connected H/C/N/O/F structure, 2–96 atoms
including H, and at most three unspecified tetrahedral or double-bond
sites (up to eight assignments). Specified sites stay fixed. Candidates
are computational possibilities. Embedding and export can fail. The
procedure preserves the input protonation and assumes a singlet. Check
both for the intended conditions. This preparation applies no pH model
or solvent. Select any implicit solvent in the subsequent study.

## Organize a project

Launch `kidepolku studio --offline --output studies` from the directory
containing your studies folder. For example, compare two calculations of
the water spectrum in a project called *Water vibrations*.

1. Select **Water** in the workspace. Open **Projects**, enter a name under
   **New project** and click **Create project**. Give each project a distinct
   name (up to 80 characters).
2. Click **Add current molecule**. The project saves this specific geometry
   in nm with its source and edit history. A generated conformer also
   records its CID and seed. You can save different conformers of one CID.
3. Enter **Research notes** (up to 4,000 characters) and click **Save
   changes**. Unsaved drafts disappear on reload. If another window saved
   a newer revision, copy your draft before discarding it and reopening.
4. Choose a completed calculation and click **Link run**. Alternatively,
   open the result first and click **Add to project**, then select a project
   and confirm with **Link run**. A link identifies a result, not a match
   between that calculation and every molecule in the project. Compare
   the input geometry and settings in each result.
5. **Open molecule** loads the structure in the workspace. **Open result**
   reads the original records and checks the linked result's SHA-256 digest.
   Neither action starts an engine. **Remove** detaches one item and leaves
   the original files alone. Each project holds up to 100 structures and
   100 run links.

Studio rechecks generated coordinates and source evidence offline. For
PubChem searches, keep the same cache and use the original `--cache-dir`.
If the evidence is missing or the geometry changes, **Save XYZ** still
exports the saved coordinates. Import that file explicitly in **nm** to
work on a local copy without a verified database identity.

Installed Studio creates `studio-projects.sqlite3` on first save in
the output folder. Keep the folder private. It is not encrypted. Close
Studio before backing up the whole folder, including the original run
directories. **Export record** downloads readable JSON with notes, molecular
snapshots, provenance and run links. It omits the underlying results and
cannot be imported as a backup. Review it before sharing. The standalone
HTML preview uses sample results and keeps projects in memory until reload.

## Compare two runs

**Compare engines** helps choose a provider before calculation.
**Projects → Compare runs** uses two completed calculations. It does
not start an engine, pool samples or estimate uncertainty.

1. Link two results in one project. Under **Compare linked results**,
   choose **Run A** as the reference and **Run B** as the second calculation.
   The initial selection follows the two most recent links, older first.
   Check the names, methods and IDs. Click **Compare runs**.
2. Read each difference as B minus A. **Swap A and B** reverses the sign
   using the same two records in memory. Screen values are rounded after
   subtraction. Bars indicate relative magnitude within a table, with no
   threshold for scientific acceptance.
3. **Practice interpreting this comparison** provides local feedback. It
   saves no answers or scores. **Download CSV** saves the numeric table with
   units and run IDs. **Comparison JSON** includes the direction, settings,
   evidence hashes and limits. Neither file includes project notes.

Installed Studio reopens both linked records through the ordinary project
checks at the current revision. It stops if either link or file fails.
The project digest covers the parsed result at link time. A legacy record
still lacks a separate original file checksum. The optional portable
**Compare water example** uses embedded results without access to the
original run folders.

### Scientific limits

- Use two distinct Studio runs for the same source record, ordered symbols,
  starting coordinates in nm and connectivity. Calculations must be
  converged, neutral singlet RHF with STO-3G or 6-31G. A shared chemical
  name alone cannot identify a common geometry.
- **Single points** require the same basis and study fingerprint. PySCF,
  Psi4 and NWChem records must document total energy in kJ/mol and negative
  gradients in input atom order in kJ/mol/nm. Older records without
  `energy_kind` must still supply matching energy and force provenance.
  Each force row is one signed Cartesian component. The summary gives
  the largest absolute component difference and the square root of the
  mean squared difference across all 3N components.
- **Harmonic calculations** can use different bases and PySCF or Psi4.
  Each must have matching optimization and frequency evidence. Studio
  requires matching isotope masses, displacement and rigid-mode count,
  positive ordered wavenumbers and no mode warnings. It compares ascending
  ranks in cm⁻¹ after independent optimizations, even for IR runs. Matching
  ranks do not prove matching motions. The comparison omits intensities,
  optimized energies and experimental assignments.
- Dynamics, optimization without frequencies, other electronic methods
  and mixtures of single points and spectra are outside these profiles.

### Water checks

For the [Classroom water template](CLASSROOM.md#optional-live-water-lab),
use PySCF STO-3G as A and 6-31G as B. The three recorded shifts were
−433.038897, −151.505894 and −245.637960 cm⁻¹. Both the basis and optimized
geometry change. These are unscaled calculations.

A separate single-point check used the **Water** example (CID 962, seed 42)
at RHF/STO-3G. With PySCF 2.15.1 as A and Psi4 1.3.2 as B, the energy
difference was +5.53 × 10⁻¹⁰ kJ/mol. The largest absolute force component
difference was 2.7334 × 10⁻⁵ kJ/mol/nm and the component RMS difference
was 1.1605 × 10⁻⁵ kJ/mol/nm. These values describe one input and software
environment. The Classroom and CID starting structures differ.

## Reopen local results

Launch `kidepolku studio --offline --output studies` again from the same
working directory if you used `studies` before. Open **Results**. Search by
compound, CID, engine, method, basis, study or run ID. **Refresh** rereads
the folder. Choose a row to inspect the plots, settings, CSV and calculation
record. Opening a result never starts a calculation or queries PubChem.

A browser refresh reconnects to an active job while the original Studio
process is alive. After restarting Studio, open the new private URL.
Only completed records can be recovered across process restarts. A stopped
engine cannot resume from these files. Failed jobs are listed in the process
that started them. Preserve their native logs for diagnosis. Unsaved geometry
edits, searches and in-tab AI statements are transient.

Each new run writes `studio-run.json` last, with the completion time in UTC,
a summary and SHA-256 digests of the local `request.json` and `result.json`.
Dates are displayed in local time. New summaries load first. On opening a run,
Studio rereads both files, checks the digests and compares the embedded
request, settings, ID and input geometry. Changes to a file can block
reopening even if only whitespace changed. The browser download is a separate
serialization with its own [disclosure digest](LEARN.md). The local digests
do not authenticate the writer, cover changes to all native engine files or
certify scientific validity.

Older original folders containing both records can appear as **Older · no
checksum** with the modification time of the result. Structural consistency
checks still apply, but there is no independent file digest. Incomplete or
unreadable folders may be omitted with a count. Keep originals when
investigating an error. Point Studio only at a trusted, private folder.
The reader examines direct children named with a 16-character lowercase
hexadecimal run ID. It skips linked directories and rejects linked records,
files over 8 MiB each and indexes over 32 KiB. It accepts no arbitrary path
from a browser. A downloaded JSON alone is insufficient to restore a run.

## Local coordinates and editing

1. **Import file** reads up to 16 KiB of text. Include all hydrogens.
   Studio sends the file only to its local process, without a database lookup.
   Inspect the coordinates in nm before running.
   - XYZ needs one frame with atom count, comment and element/x/y/z rows.
     Choose Å or nm explicitly.
   - MOL and SDF use 3D V2000 in Å with explicit hydrogens. RDKit checks
     the selected molecule without generating a conformer. Use one connected
     structure without charges, isotope labels, radicals or query atoms.
     End each SDF record with `$$$$`. Select a one-based record explicitly
     if there are several. Property fields do not set calculation parameters.
   - PDB uses Å. Supply one residue in one model with unique positive
     serials, full occupancy, B factors, element columns 77–78 and no
     charge labels. Resolve alternate sites separately. No protein repair,
     assembly generation or inference of missing hydrogen coordinates.
2. Select an atom and choose **Edit atom**. Drag the highlighted atom in
   the viewing plane, rotate the background to change that plane or enter
   X, Y and Z in nm. The coordinates refer to the original molecular axes.
   Changing the atom selector resets an unapplied draft. **Apply to copy**
   changes one atom. **Undo** restores the previous version while the
   session retains it. Use **Save XYZ** before switching structures.
3. **Save XYZ** writes nm, marked on line two. Select nm when importing
   that file. Some other readers assume Å. In Python use
   `Molecule.from_file("geometry-nm.xyz", unit=nm)`. An XYZ export carries
   the ordered coordinates. Keep the JSON for the full source history.
4. Review the coordinates and model, then select a single point,
   optimization or a supported harmonic calculation. The server verifies the geometry hash again. A new copy
   has no verified CID. Only the original record can start a water study.

Imported files require 2–64 atoms (H, C, N, O, F), coordinates within
±10 nm per axis, pair distances of at least 0.01 nm and an even electron
count. Studio assumes a neutral singlet. Check valence, stereochemistry,
protonation and spin yourself. MOL/SDF connectivity and PDB CONECT pairs
are retained on edits. Without explicit bonds, lines use a distance threshold
of 1.3 times the sum of RDKit covalent radii. Check the connectivity after
editing. Lines cannot establish chemical identity or force-field parameters.
The original file SHA-256 or parent PubChem receipt and seed, each
one-based atom ID, before/after positions and parent hashes appear in
`request.json` and the result JSON. Studio also records the SDF record
number or PDB atom labels when applicable. Keep the original file separately.
A session retains up to 64 local snapshots and 32 edits per lineage.

## Methods and requirements

Database conformer preparation uses RDKit 2025.9.6, ETKDGv3 with explicit hydrogen
atoms and a user-visible seed (42 initially). The direct CID route accepts neutral,
connected molecules of 2–64 atoms made of H, C, N, O and F with resolved
supported stereochemistry. The electronic profiles assume a singlet.
Radicals, labelled isotopes and mapped SMILES are excluded. A database hit
alone never establishes a suitable model.

| Study | Providers | Conditions and outputs |
| --- | --- | --- |
| Single point | [tblite](MOLECULAR_ENGINES.md) | GFN1-xTB or GFN2-xTB, install the `tblite` extra |
| Single point | [OpenMOPAC](MOLECULAR_ENGINES.md) | PM7 heat of formation and forces, requires `mopac` |
| Single point | [Psi4](NATIVE_SINGLE_POINTS.md) | RHF, STO-3G or 6-31G, requires the `psi4` CLI |
| Single point | [DFTB+](NATIVE_SINGLE_POINTS.md) | SCC-DFTB with mio-1-1, requires `dftb+` and `KIDEPOLKU_DFTB_SK` |
| Single point | [Quantum ESPRESSO](NATIVE_SINGLE_POINTS.md) | Molecular PBE/PAW, requires `pw.x` and `KIDEPOLKU_QE_PSEUDO`, centred within ±4.5 bohr per axis |
| Experimental single point | [ORCA 6](MOLECULAR_ENGINES.md) | RHF, STO-3G or 6-31G, licensed executable required, native run unverified |
| Single point | [xTB](XTB.md) | GFN2-xTB energy and ordered forces in vacuum or implicit ALPB solvent |
| Single point | [PySCF or NWChem](QUANTUM.md) | RHF or PBE0 with STO-3G or 6-31G |
| Single point | [CP2K](CP2K.md) | PBE/GTH, DZVP-MOLOPT-GTH, isolated molecule within the documented cell limits |
| [Geometry optimization or Optimize + frequencies](VIBRATIONS.md) | PySCF or Psi4 (RHF), tblite (GFN1 or GFN2), DFTB+ (SCC-DFTB) | Shared Cartesian BFGS, neutral singlets, 2–12 atoms, optional `vibrations` extra |
| [Optimize + IR spectrum](INFRARED.md) | PySCF or Psi4 (RHF), tblite (GFN2), DFTB+ (SCC-DFTB) | Same size and spin limits, positive harmonic modes, checked total dipoles |
| Geometry optimization | xTB | Tight GFN2-xTB in vacuum or implicit ALPB solvent, separate endpoint evaluations and an initial/final 3D viewer |
| [Molecular preparation](SOLUTION.md#reuse-a-water-preparation) | OpenMM or GROMACS | One fixed form, separate counterion and added salt, reusable water settings |
| [Dynamics in water](SOLUTION.md) | OpenMM or GROMACS | One organic solute, Sage, TIP3P, NVT or NPT, Gasteiger or AM1-BCC |

Install engines separately. For PySCF use the `pyscf` extra. Small-molecule water-box
preparation requires the `openff` extra including OpenMM, even with GROMACS.
GROMACS also requires `gmx` and the `mdanalysis` extra. AM1-BCC needs
AmberTools. Detection is a presence check. Missing or incompatible
providers do not cause automatic substitution. Installed LAMMPS profiles
cover other systems and are not used for these PubChem calculations.

To try **Optimize + frequencies**, install `python -m pip install ".[rdkit,pyscf,vibrations]"`
from a checkout. Choose **Water** in Studio, then **Optimize + frequencies**,
**PySCF**, **RHF** and **STO-3G**. Review the Python request and the first
gradient input. Confirm the local run. The same model is used for every
step. Water needs 18 additional gradients after optimization. Compare the
two geometries, inspect the mode list and export the CSV and JSON.
The frequency chart shows signed wavenumbers. Choose **Optimize + IR spectrum**
to calculate integrated intensities from dipole changes at those same points.

For any isolated-molecule task, click **Compare engines** to inspect the
available methods, basis sizes where relevant and number of displaced
gradients. Missing prerequisites and incompatible geometries are flagged.
Choosing an option sets the form for review. Only **Run calculation** starts
a job. A portable preview lists example profiles without checking your system.

In the result, select a mode row or a line in the IR spectrum. Click
**Play mode** to watch the movement. **Pause** stops it and **Reset** returns
to the optimized positions. Drag to rotate or use the slider to inspect
the two extremes. Motion uses the computed Cartesian vectors, with the
largest displacement scaled to 0.012 nm and a display cycle of about two
seconds. The display has no physical time or amplitude calibration.
The saved geometry stays unchanged. Nonpositive modes have no playback.
Check the calculation warnings before interpreting the plot.

Water studies use a 1 fs timestep and 50 fs sampling. Choose 0.05–10 ps in
whole sampling intervals, 273–330 K, 0.05–0.2 mol/L, 0–5 NaCl pairs and
optionally an NPT target of 0.1–100 bar. Initial target density is 1 g/cm³.
Short NPT runs can fail if the sampled volume never changes. Curves include
startup. Do not infer equilibration, a reliable uncertainty or solubility.
Check the recorded minimization status and model limitations.

## Evidence and interpretation

Each run gets its own directory. Keep `request.json`, `result.json`,
`engine/provenance.json` and the native files together. The request
includes the original search evidence, settings, ordered coordinates in
nm, bonds and a geometry SHA-256. Single-point and optimization CSV files contain energy (PM7 heat of formation or total energy)
in kJ/mol and Cartesian forces in kJ/mol/nm. The chart shows the magnitude
of each vector. The optimization chart uses the final geometry.
For harmonic runs the CSV export contains signed modes. Inspect
`engine/frequencies/hessian.json` for raw derivatives and
`engine/frequencies/provenance.json` for masses and gradient hashes.
The result JSON retains the endpoint forces, ordered displacement vectors
and calculation receipts. IR adds a CSV of wavenumbers and intensities,
a stick spectrum in `engine/frequencies/infrared/infrared.svg` and an IR
receipt with the dipole derivatives. See [infrared checks](INFRARED.md).
For NPT,
`observables.csv` joins thermodynamic and cell files only when their time
columns match. Inspect paths and native logs for local identifiers before
sharing. A portable preview of stored results cannot start a job.

For an offline Python equivalent of an example, try

```python
from kidepolku import XTB
from kidepolku.studio import example

compound = example(cid=2519)
study = compound.quantum(
    confirm_cid=2519, seed=42, method="GFN2-xTB", charge=0, multiplicity=1
)
print(study.translate(backend=XTB()))
```

For seed 42, our caffeine preview had 24 sites. C1–N2 measured
0.14332 nm and C1–N2–C3 measured 126.42°. These are measurements of one
generated conformer. They are not experimental or optimized values.

## Example data

The small read-only snapshots in `studio/examples.json` contain the original
NCBI PubChem PUG REST exact-name CID and property responses, retrieval
timestamps and SHA-256 hashes. The reader reconstructs the query URLs
and checks both responses before use. Source records are
[caffeine](https://pubchem.ncbi.nlm.nih.gov/compound/2519),
[aspirin](https://pubchem.ncbi.nlm.nih.gov/compound/2244),
[benzene](https://pubchem.ncbi.nlm.nih.gov/compound/241),
[ethanol](https://pubchem.ncbi.nlm.nih.gov/compound/702),
[acetone](https://pubchem.ncbi.nlm.nih.gov/compound/180) and
[water](https://pubchem.ncbi.nlm.nih.gov/compound/962).
See [Kim et al. (2018)](https://doi.org/10.1093/nar/gky294),
[PubChem data sources](https://pubchem.ncbi.nlm.nih.gov/sources/)
and [NOTICE](../NOTICE). Database records retain their source terms.
