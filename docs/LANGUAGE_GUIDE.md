# Kidepolku language guide · [العربية](LANGUAGE_GUIDE_AR.md)

[Project website](https://elafifi-oussama.github.io/Kidepolku/) · [Kidepolku on YouTube](https://www.youtube.com/@Kidepolku/videos)

## Run the visual workspace

From a checkout with Python 3.11+, install the drawing extra and start
[Studio](STUDIO.md). Open the full private link in the terminal.

```bash
python -m pip install ".[rdkit]"
kidepolku studio
```

Select a saved example or submit a public name, formula or SMILES.
Choose the CID explicitly. Drag to rotate and select two atoms to
measure distance in nm or three for an angle in degrees. The second atom
is the vertex. Review the engine, method and settings under **Calculation**.
**Run calculation** uses the whole molecule and an installed provider.
**Results** shows plots, CSV exports and provenance. Use `--offline`
to stay within the local examples and cache. Treat short runs as tests.

## Inspect motion and stability

1. Choose **Analyze → Argon · recorded example**. Under **Observable**, select
   **RMSD** and move the slider to 4 ps. The fitted displacement from frame 0
   reaches 0.261081 nm. The half-window check flags possible drift. A withheld
   standard error means the uncertainty is unresolved.
2. Select **RMSF** to inspect fluctuations by atom, or **Pair distance and
   contacts** to see how often atoms 1 and 2 were closer than 0.4 nm. Switch
   to **Pressure** for the full series in MPa. All samples include startup.
3. For a new LAMMPS trajectory, use `LAMMPS(image_flags=True, dump_every=10)`
   in your Python run. In installed Studio choose **LAMMPS · custom dump**,
   select the dump, enter the integration timestep in fs and confirm the
   unit style and IDs. For RMSD, choose a fit explicitly. Use **Analyze files**,
   **Export CSV** and **Analysis JSON**. [File requirements](STUDIO_ANALYSIS.md)
   include a trusted writer map for DCD and a whole starting selection for
   displacement analysis. Diagnostics cannot prove equilibration.

### Inspect a protein in motion

Under **Analyze → Data source**, select **Ubiquitin · OpenMM example**.
Change **Observable** to ask four questions about the same frames.

1. **3D trajectory viewer** — press **Play**, rotate the chain and pick
   up to three Cα sites for a Cartesian distance or angle. The lines guide
   the eye along the sequence.
2. **Cα contact map** — choose two residues. At a cutoff of 0.8 nm, 351
   distinct pairs came within the cutoff at least once, including neighbors.
3. **Radius of gyration** — the mean for all 1,231 protein atoms was
   1.190596 nm. There are too few samples for a reliable corrected SEM.
4. **Hydrogen bond · assigned triple** — the Lys27 N–H and Ile23 O passed
   both geometric criteria in 28 of 31 frames. Inspect the other three by
   moving the cursor to orange points.

This 1.2 ps recording includes startup after capped minimization. It cannot
establish stability or a bond lifetime. For local files use **PDB + DCD +
atom map**. [Check the writer metadata and thresholds](STUDIO_ANALYSIS.md#inspect-a-protein)
before interpreting the results.

### See the fold and measure its motion

In the molecule workspace select **Explore 3D → Space fill** to see how
atoms occupy space. Switch to **Ball & stick** for connectivity. Use
**Analyze → Ubiquitin · OpenMM example → 3D protein explorer** to inspect
the fold. **Expand** enlarges the scene. The ribbon shows simplified DSSP
classes. Drag to rotate and press **Play** to follow the saved frames.

Use **Observable** to choose **SASA**, **DSSP**, **Ramachandran** or
**Hydrogen bonds · backbone scan**. The scan considers explicit backbone
N–H donors and backbone O acceptors at least two residues apart. Use
the assigned triple tool for an individual site. In Python with a mapped,
whole single chain and the `mdanalysis` and `mdtraj` extras, use

```text
>>> protein = trace.protein(whole=True)
>>> print(protein.sasa().totals[0])
>>> print(protein.secondary_structure()[0])
>>> print(protein.ramachandran().phi[0][0])
>>> print(len(protein.backbone_hbonds()))
```

See [inputs, definitions and checks](STUDIO_ANALYSIS.md#protein-tools).
DSSP implementations can disagree. A φ/ψ point alone cannot grade a model.

### Explore a protein and ligand

Open **Analyze → BRD4 + JQ1 · 3MXF example**. Select **Surface** to see
where JQ1 sits, then **Pocket** to inspect nearby residues. Try the same
deposited structure offline in Python.

```python
from kidepolku import ProteinComplex, nm

complex_model = ProteinComplex.example()
pocket = complex_model.binding_pocket(within=0.40 * nm)
print(len(pocket.residues), len(pocket.contacts))
nearest = pocket.contacts[0]
print(nearest.protein.name, nearest.ligand.name, nearest.distance)
```

At 0.40 nm the example has 10 residues and 47 heavy-atom pairs. The
closest pair is Asn140 ND2 and JQ1 NAP at 0.31485 nm. Use **Protein +
ligand · PDB** in installed Studio to choose a ligand and alternate label
from your own file. This [geometric contact map](STUDIO_ANALYSIS.md#protein-and-ligand-in-one-pdb)
uses the deposited pose. It cannot determine binding strength.

### Inspect hydrogen geometry

The deposited 3MXF coordinates give 47 contacts and no H positions. Request
the saved protein model explicitly to inspect a possible hydrogen bond.

```text
>>> from kidepolku import ProteinComplex, nm
>>> model = ProteinComplex.example()
>>> raw = model.interactions(within=0.40 * nm)
>>> print(len(raw.contacts), raw.provenance["hydrogens"]["hydrogen_count"])
47 0
>>> screen = model.interactions(within=0.40 * nm, hydrogens="recorded")
>>> hit, = screen.hydrogen_bond_candidates
>>> print(hit.hydrogen.name, round(hit.hydrogen_acceptor.value, 5), round(hit.angle_degrees, 2))
HD21 0.21794 162.58
```

In Studio choose **Hydrogen source → Modelled H · pH 7** and **H-bond
candidates**, then **Focus pair**. For Asn140 ND2 and JQ1 NAP, the
HD21–NAP distance is 0.21794 nm. HD22 gives an angle of only 46.06°.
The [geometric screen](INTERACTIONS.md) uses H positions from the isolated
protein. Check the chemistry before interpreting the result. For your own
PDB the default screen requires an explicit, unique CONECT partner for H.

### Compare ligand poses

Install `python -m pip install ".[docking]"`. Use the 3MXF pocket to test
where AutoDock Vina places a fresh JQ1 conformer.

```text
>>> from kidepolku import Docking
>>> plan = Docking.example()
>>> print(plan.review)
```

Check the +1 CCD form, protein preparation and 2.2 nm cube. If appropriate,
continue in the same interpreter.

```text
>>> result = plan.run(seed=42, reviewed=True)
>>> for pose in result.poses:
...     print(pose.rank, pose.score_kcal_per_mol, pose.rmsd)
```

Here the top pose scored −7.947 kcal/mol with a crystal RMSD of 0.0568 nm.
The score cannot establish affinity. In **Analyze → Dock ligand · Vina**
use **Crystal overlay** to compare poses. For other compounds, use
**Dock in BRD4** after [ligand preparation](LIGAND_PREPARATION.md).
Only the [JQ1 control](DOCKING.md) has a reference RMSD.

### Follow the selected pose in water

Use the [OpenFF and docking environment](COMPLEX_MD.md). With the
preceding search result, select the rank you want to inspect.

```text
>>> startup = result.dynamics(pose=1)
>>> print(startup.review)
```

Check the ligand charge, receptor and temperature target before proceeding.

```text
>>> md = startup.run(seed=42, steps=200, every=10, reviewed=True)
>>> end = md.samples[-1]
>>> print(end.time, end.ligand_rmsd, end.protein_rmsd, end.contacts)
```

In one BRD4–JQ1 startup the final values were 0.2 ps, 0.04268 nm,
0.02673 nm and 42 heavy atom pairs within 0.40 nm. The ligand and
protein use one protein Cα fit to the minimized first frame. The final
temperature was 191.8 K at a target of 300 K. This short transient
cannot establish equilibration or binding stability.

### Which residues contact the ligand?

In **Protein–ligand → Interaction map**, choose **Hydrogen geometry**.
Use the menu above the 3D view to compare the two site combinations for
system residue A:ASN99. In the recorded BRD4–JQ1 startup they pass in
19 and 14 of 21 samples. Their combined residue count is 21 because
each frame counts once. Try frame 8 to see a change.

Call `show_contacts(md)` with the startup run above.

```python
def show_contacts(md):
    report = md.interactions()
    for phase in report["stages"]:
        for hit in phase["residues"]["hydrophobic"]:
            print(phase["ensemble"], hit["residue"], hit["occupancy"])
```

Try `contact`, `hydrogen`, `salt_bridge`, `parallel` or `edge_face`
instead. Use `phase["pairs"]` for individual sites. Keep the original
`placed.sdf` and run directory together. The [geometric rules](COMPLEX_MD.md#interaction-map)
screen saved frames separately for NVT and NPT. Percentages cannot
establish bond lifetimes or binding strength.

### Which waters bridge the protein and ligand?

Call `show_waters(md)` on the same saved solvated complex, or choose
**Protein–ligand → Water bridges** in Studio. In the recorded startup,
water O #18593 passed both proximity tests in five of 21 frames.
Neither nearby water passed the two simultaneous hydrogen tests.

```python
def show_waters(md):
    for phase in md.water_bridges()["stages"]:
        print(phase["ensemble"], phase["pocket_counts"])
        for link in phase["connections"]:
            print(link["sites"], link["occupancy"], link["oxygen_serials_by_frame"])
```

`bridges` keeps the same oxygen. `connections` lets another water
take its place at the same two endpoint atoms. Read the
[geometry and sampling limits](COMPLEX_MD.md#water-bridges) before
interpreting the fractions. They cannot establish residence times.

### Does the interaction recur across replicas?

In **Protein–ligand → Compare replicas**, choose a phase and interaction
class. The timelines show one independent startup per row. Use the same
reviewed pose with distinct startup seeds such as 42, 142 and 242.

```python
from kidepolku import compare_interactions


def compare_contacts(starts, conditioned):
    report = compare_interactions(*conditioned, startups=starts)
    for phase in report["stages"]:
        for kind in ("contact", "hydrogen", "water_bridge"):
            for row in phase["classes"][kind]["residues"]:
                print(phase["ensemble"], row["residue"], row["occupancies"], row["sem"])
    return report
```

Pass the original startups in the same order as their NVT + NPT runs.
For startups alone, call `compare_interactions(*starts)`. Absent hits
count as zero. Each replica has equal weight. The uncertainty comes
from the variation between runs. Equal fractions give no usable
interval. See [the comparison rules](COMPLEX_MD.md#interaction-replicas)
for the limits of these short simulations.

### Follow a ligand in its pocket

Open **Protein–ligand → Ligand stability**. Choose a seed and drag the
timeline. Compare the mint starting pose with the current ligand.
**Centroid shift** follows its centre. **Shape RMSD** measures internal
change after removing rigid motion. The distance unit is nm and the
rotation unit is degrees.

```python
from kidepolku import compare_ligand_stability


def inspect_ligand(starts, conditioned):
    motion = conditioned[0].ligand_stability()
    print(motion["units"], motion["stages"][-1]["frames"][-1]["values"])
    result = compare_ligand_stability(*conditioned, startups=starts)
    for stage in result["comparisons"]:
        pose = stage["metrics"]["pose_rmsd"]
        print(stage["ensemble"], pose["mean"], pose["sem"], pose["unit"])
    return result
```

Pass the saved startups and their conditioning runs in matching order.
For one run, use `md.ligand_stability()` alone. Each comparison fits
the protein to that run's step zero, including through the switch to NPT.
The [three-run example](COMPLEX_MD.md#ligand-stability) gives an NPT
pose RMSD of 0.0635 ± 0.0050 nm (between-run SEM). This measures early
motion and cannot establish binding stability.

### Track movement in a binding pocket

Open **Protein–ligand → Pocket dynamics**. Choose a measurement, site
and phase. The blue highlight follows your selected residues. Use the
timeline to compare the current frame with step zero. The table shows
the summary for each run and the uncertainty across independent runs.

```python
from kidepolku import compare_pocket_dynamics


def inspect_pocket(starts, conditioned):
    pocket = conditioned[0].pocket_dynamics()
    print(pocket["view"]["residues"])
    comparison = compare_pocket_dynamics(*conditioned, startups=starts)
    for row in comparison["comparisons"][-1]["metrics"]["ca_rmsf"]:
        print(row["sites"], row["mean"], row["sem"], "nm")
    return comparison
```

Pass the original startups and their matched conditioning runs. Compare
the same six residues across runs. For just one run use
`md.pocket_dynamics()`. The [ten measurements](POCKET_DYNAMICS.md)
describe local geometry. A sampled contact streak cannot establish a
contact lifetime.

### Check the startup before interpreting motion

In Studio choose **Mode · General** to switch to **Molecular dynamics**
or **Protein–ligand**, then **Equilibration & stability**. **All tools**
returns to General. Compare the recorded windows without running anything.
For the local startup above, install [MDTraj and the pinned
environment](COMPLEX_MD.md). Review 500 NVT steps followed by 2,500 NPT
steps at 300 K and 1 bar, then explicitly approve the extra calculation.

```text
>>> from kidepolku import bar
>>> run = md.equilibrate(seed=84, pressure=1*bar, reviewed=True)
>>> for phase in run.stability()["stages"]:
...     temp = phase["metrics"]["temperature"]
...     print(phase["ensemble"], temp["mean"], temp["unit"], temp["warnings"])
```

In one control, the NPT halves averaged 266.86 and 287.24 K. The temperature
was still changing. The diagnostic withheld uncertainty and kept every
sample. Inspect RMSF and contact fractions as descriptions of the saved
frames. The short run cannot certify equilibrium or binding stability.

### Continue a checked NPT calculation

From the reviewed conditioning result above, use a fresh seed once. Then
reopen a completed block in the same CPU environment and omit the seed.

```text
>>> from kidepolku import ComplexRun
>>> a = run.extend_npt(steps=1000, every=10, seed=114, reviewed=True, directory="npt1")
>>> b = ComplexRun.open("npt1").extend_npt(steps=1000, every=10, reviewed=True, directory="npt2")
>>> window = a.npt_window(b, discard=0)
>>> print(window["metrics"]["pressure"]["warnings"])
```

In Studio open **Equilibration & stability**. Use **Review NPT extension**
and then **Review checkpoint restart**. The recorded [two blocks](COMPLEX_MD.md#resume-npt-in-separate-blocks)
form one trajectory. Both lacked enough effective pressure samples for a
reliable uncertainty.

For independent files, open **Molecular dynamics** and choose **OpenMM
state CSV**, **GROMACS energy** or **LAMMPS log**. Enter the atom count
and timestep for a supported GROMACS cell. **Leading samples to discard**
defaults to zero. [Match the time windows](STUDIO_ANALYSIS.md#compare-engine-reports)
before comparing energies. OpenMM's state reporter has no pressure column.

### Review protein preparation

Select **Analyze → Prepare protein · PDB** to inspect the BRD4 chain before
changing it. The Python path needs the optional openmm extra.

```text
>>> from kidepolku import ProteinPreparation
>>> plan = ProteinPreparation.example(altloc="A")
>>> print(plan.missing_atoms)
('A:141:LYS:CD', 'A:141:LYS:CE', 'A:141:LYS:NZ')
>>> print(plan.review)
```

Review the excluded molecules and alternate sites before approving the
[protein-only model](PROTEIN_PREPARATION.md). At pH 7 the example adds
three heavy atoms and 1,059 hydrogens. The isolated protein charge is +1 e.
The model excludes JQ1 and does not predict pKa or binding strength.

### Simulate an isolated protein in water

Continue with the reviewed BRD4 plan above. In **Proteins** choose
**Simulate in water** after preparing the chain. For Python, use

```text
>>> from kidepolku import OpenMM, kJ_per_mol, nm
>>> protein = plan.prepare(pH=7, seed=42, reviewed=True, rebuild_missing=True)
>>> box = protein.in_water(seed=84, nvt_steps=25, npt_steps=50, ca_restraint=500*kJ_per_mol/nm**2)
>>> print(box.review)
```

Check the charge, solvent and counts before approving. The spring acts
on Cα sites through minimisation and NVT, then switches off for NPT.

```text
>>> run = box.run(backend=OpenMM(), reviewed=True)
>>> print(run.temperature, run.pressure, run.density)
>>> print(run.measurements["metrics"]["ca_rmsd"]["values"][-1])
```

The example has 7,340 waters, 20 sodium and 21 chloride ions. Ten NPT
observations are too few for a reliable SEM. Compare temperature and
pressure with their targets. A small RMSD cannot establish stability.
See [the OpenMM controls and recording](OPENMM_TOOLS.md).

### Continue a completed NPT block

Use the same CPU hardware and OpenMM build. Keep the whole local run
directory. After restarting Python, replace `run.directory` with its path.

```text
>>> from kidepolku import ProteinRun
>>> prior = ProteinRun.open(run.directory)
>>> print(prior.review_extension(steps=500))
```

Only approve a trusted checkpoint after checking its identity and duration.

```text
>>> block = prior.extend_npt(steps=500, reviewed=True)
>>> report = prior.npt_window(block)
>>> print(report["frames"], report["metrics"]["temperature"]["mean"])
```

For the example above this gives 110 observations from one correlated
trajectory. The original 50 NPT steps and the extra 500 each contribute
one sample every five steps. Use `discard=` in `npt_window` to omit an
explicit number of observations. In **Proteins → Protein in water**,
select **Saved in this session → Review continuation**. See
[limits and continuity checks](OPENMM_TOOLS.md#continue-a-saved-run).

### Which residues moved most?

With the OpenMM and MDTraj extras installed, analyze the two saved NPT
blocks above as a single trajectory. Use `prior.protein_stability()`
to inspect only the first block.

```text
>>> structure = prior.protein_stability(block)
>>> values = structure["ca_rmsf_nm"]
>>> print(structure["labels"][values.index(max(values))], max(values), "nm")
>>> print(structure["gyration"]["mean"], "nm")
>>> print(structure["backbone"]["counts"][-1], structure["dssp"][-1])
```

In **Proteins → Protein in water → Protein stability** choose a measurement.
The first retained frame defines the Cα fit. Each fluctuation is measured
about that site's fitted mean. Radius uses all protein masses. Backbone
counts describe sampled geometry. The DSSP letters follow residue order.
Short windows cannot prove stability. See [methods and limits](OPENMM_TOOLS.md#protein-stability).

### Choose a ligand form

In **Analyze → Prepare ligand · 3D**, select an aspirin card and review its
formal charge before confirming. The same saved input works offline with
the RDKit extra. Run through the review first, then choose the form.

```text
>>> from kidepolku import LigandPreparation
>>> from kidepolku.studio import example
>>> ligand = LigandPreparation.from_pubchem(example(2244), confirm_cid=2244)
>>> print(ligand.forms)
>>> model = ligand.prepare(form="carboxylate", reviewed=True)
>>> print(model.formula, model.charge)
C9H7O4- -1 e
>>> model.save("aspirin-anion")
```

The supplied acid has 21 atoms and zero formal charge. The selected
carboxylate has 20 atoms. For local input, try
`LigandPreparation.from_smiles("CCN")` and inspect its forms. See the
[limits and file checks](LIGAND_PREPARATION.md). One isolated conformer
cannot establish the preferred state at a given pH or a binding pose.

### Inspect structure and diffusion

In **Analyze**, select **RDF**. The highest shell of the recorded 216-site
example spans 0.36–0.38 nm. Select **MSD** to read 0.016018 nm² at lag 1 ps.
A lag is the difference between two saved times. Each lag uses all possible
starting frames. In Python, for a mapped periodic trajectory with image flags
and a selection of one element, use

```text
>>> shells = trace.rdf(sites, edges=[i / 50 * nm for i in range(51)])
>>> motion = trace.unwrap().msd(sites, max_lag=50)
>>> print(motion.times[-1], motion.values[-1], motion.origins[-1])
```

For **Self-diffusion**, inspect the separate five-path example. Expand
**Estimates by seed**. The conditional mean D is 0.002035 nm²/ps, with a
between-path 95% Student interval of 0.001917–0.002154 nm²/ps. To make
your own files, run `python examples/argon_diffusion.py` with local LAMMPS
and select **LAMMPS · diffusion replicas**. Use only independent samples of
the same physical protocol. See the [lag and drift checks](STUDIO_ANALYSIS.md#self-diffusion-from-independent-paths).

## Assign a lab by subject

Open **Classroom → Create**. Try **Protein structure**, choose a contact
threshold and a class size, then **Create assignment**. Use **Try as student**
or **Download assignment** for your group. **Solve** accepts the class file
and a variant number. Return **Download response** to the instructor.
In **Review**, import the responses and export individual feedback. A teacher
reviews the written reasoning. The [Classroom guide](CLASSROOM.md) also
covers quantum chemistry, molecular dynamics and liquid physics.

Use **Save draft → Open draft** to pause a learner response. Instructors
can use **Save review → Open review** to continue reviewing several
responses. Keep the review file private. In **Quantum chemistry**, choose
**Review STO-3G** or **Review 6-31G** in installed Studio for an optional
[PySCF water lab](CLASSROOM.md#optional-live-water-lab). A separate
**Run calculation** is required for each basis. Return to the same output
folder and search **Results** to reopen a finished study after a restart.

## Keep a research project

Select a molecule, open **Projects**, name your study and click **Create
project**. **Add current molecule** saves this geometry in nm. Record your
question under **Research notes** and click **Save changes**. From a
completed result, choose **Add to project**, select the study and click
**Link run**. Use **Open result** to inspect the checked original without
running the calculation again. Restart installed Studio with the same
`--output` folder. Keep the original result folders and any PubChem cache.
**Export record** includes private notes and links. The HTML preview
forgets projects on reload. [Storage and limits](STUDIO.md#organize-a-project).

## Compare two calculations

In **Projects**, link the two [Classroom water runs](CLASSROOM.md#optional-live-water-lab).
Set **Run A** to STO-3G and **Run B** to 6-31G. Click **Compare runs**.
The first ranked wavenumber falls by about 433.039 cm⁻¹. **Swap A and B**
reverses the sign. Try **Practice interpreting this comparison** and
export CSV or JSON. Ranking alone cannot identify a motion. You can also
compare RHF single-point energies and forces with the same basis and
geometry. [Supported comparisons](STUDIO.md#compare-two-runs).

## Practice the science before writing code

Open **Learn**, select atoms in order, and use **Check answer** for feedback.
After five questions choose **See practice report** and **Save printable report**.
An optional AI disclosure describes the tasks where you used help. The
percentage is based only on what you report. It never changes your score.
In **Results**, open a completed calculation to export a separate research
statement. [How to interpret these reports](LEARN.md).

## Optimize and check vibrations

Install `python -m pip install ".[vibrations,pyscf]"` in the source checkout.
The second call reuses the optimized geometry and the same provider.

```pycon
>>> from kidepolku import Substance, PySCF
>>> water = Substance("water").quantum(method="RHF", basis="STO-3G", charge=0, multiplicity=1)
>>> optimized = water.optimize(backend=PySCF())
>>> print(optimized.energy_change)
>>> modes = optimized.frequencies()
>>> print(modes.wavenumbers, modes.warnings)
```

For this fixed starting water geometry, RHF/STO-3G lowered the energy by
7.451332 kJ/mol. The three calculated harmonic wavenumbers were
2170.05, 4140.01 and 4391.07 cm⁻¹. A negative value denotes an imaginary
mode. Review warnings even when the optimization converges. These values
depend on the model. [See the method, alternatives and limits](VIBRATIONS.md).
The shared optimizer covers neutral singlets with 2–12 atoms.

## See which atoms move and how strong each line is

Use the water study and modes above. Compare providers without starting
a calculation. For RHF/STO-3G the matching providers are PySCF and Psi4.
Both need 18 displaced gradients after optimization. The next step uses
the dipoles saved at those same points.

```pycon
>>> for option in water.engines_for("infrared"):
...     print(option.engine, option.workload, option.reason)
>>> spectrum = modes.infrared_spectrum()
>>> print(spectrum.intensities)
>>> print(spectrum.plot())
```

PySCF gave 7.238, 44.287 and 29.973 km/mol in order of increasing
wavenumber. In Studio choose **Water** and **Optimize + IR spectrum**,
then **Compare engines**. Select the model and review it before running.
Click a line and **Play mode** to inspect the magnified atomic motion.
[These calculated harmonic intensities](INFRARED.md) depend on the
electronic model. The display speed is for inspection only.

## Import a file, move one site and calculate

Use **Import file**. For one XYZ frame choose Å or nm. A 3D V2000 MOL,
SDF or single PDB residue uses Å. Include all hydrogens. Choose a record
for a multi-molecule SDF. Resolve PDB alternate sites first. See the
[file limits](STUDIO.md#local-coordinates-and-editing).
Pick an atom in the 3D view and open **Edit atom**.
Drag the highlighted site or enter X, Y and Z in nm. **Apply to copy**
keeps the original available through **Undo**. **Save XYZ** exports nm.
Local copies support isolated studies on 2–64 atoms (H, C, N, O and F).
Check the neutral singlet assumption. Estimated lines cannot confirm
bond orders or stereochemistry. A modified copy has no verified CID.

Install `python -m pip install ".[rdkit,tblite]"` for a local calculation.
Use the exported file or select a saved example in Studio.

```pycon
>>> from kidepolku import Molecule, TBLite, nm
>>> molecule = Molecule.from_file("geometry-nm.xyz", unit=nm)
>>> study = molecule.quantum(method="GFN2-xTB", charge=0, multiplicity=1)
>>> result = study.run(backend=TBLite())
>>> print(result.energy_kind, result.energy)
```

[Engine checks](MOLECULAR_ENGINES.md) cover GFN1-xTB and GFN2-xTB in
tblite, neutral PM7 heat of formation in MOPAC, and an experimental
ORCA 6 RHF route awaiting native validation. Keep heat of formation
separate from total electronic energy. A large torque in an isolated
xTB gradient now stops the calculation for review.

To calculate the second structure in [water.sdf](../examples/water.sdf),
install the RDKit extra, put `psi4` on your PATH and work in `examples/`.

```pycon
>>> from kidepolku import Molecule, Psi4
>>> water = Molecule.from_file("water.sdf", record=2)
>>> study = water.quantum(method="RHF", basis="STO-3G", charge=0, multiplicity=1)
>>> result = study.run(backend=Psi4())
>>> print(result.energy, result.forces)
```

[DFTB+ and Quantum ESPRESSO](NATIVE_SINGLE_POINTS.md) require external
parameter files and their own explicit method choices. Compare forces
at the same coordinates. Keep the energy convention with each result.

## Search by formula and choose visually

Install the `rdkit` extra for local drawings. A new search sends the
formula to PubChem. `CO` and `Co` identify different compositions.
A shared formula can return isomers, ions, isotopes or mixtures.

```bash
kidepolku search --formula C8H10 --html isomers.html
kidepolku search --formula H2O --html water.html
```

Open the files locally. Compare the three xylene positions with
ethylbenzene. In the water page select **Choose structure** for water
(CID 962), then **Save selection**. Move the JSON to your working directory.
**Python** shows example code for the choice. Keep the original cache.

```pycon
>>> from kidepolku import Ligand, CP2K
>>> hits = Ligand.search(formula="C8H10", offline=True)
>>> print(hits)
>>> water = Ligand.from_selection("kidepolku-962.json")
>>> study = water.quantum(
...     confirm_cid=962,
...     seed=42,
...     method="PBE",
...     basis="DZVP-MOLOPT-GTH",
...     charge=0,
...     multiplicity=1,
... )
>>> print(study.translate(backend=CP2K()))
```

Reading the selection checks the two cached PubChem responses offline.
Change the example CID only after reviewing the new identity. To run,
use `result = study.run(backend=CP2K())` with [CP2K and its data](CP2K.md).
This model computes isolated neutral single-point energies and forces.
Use [compound search](COMPOUND_SEARCH.md) for limits and simulation routes.

## Choose the structure before simulation

One name can return mixtures and distinct isomers with the same formula.
Compare the IUPAC names, charges, InChIKeys and CIDs before selecting.
A cache miss sends the query to PubChem. The optional local HTML sheet
works offline. Install the `rdkit` extra for 2D drawings. Filter the first
xylene page by `C8H10` to see how the two groups sit on the ring.

```bash
kidepolku search xylene --html xylene.html
kidepolku search caffeine --exact
kidepolku search caffeine --page 2 --details
```

```pycon
>>> from kidepolku import Ligand
>>> hits = Ligand.search("xylene")
>>> print(hits)
>>> for hit in hits.matches:
...     print(hit.cid, hit.iupac_name, hit.formula, hit.inchikey)
>>> para = hits.choose(cid=7809)
```

Only select a CID after reviewing its structure on the displayed page.
Our xylene records were 7237 (ortho), 7929 (meta) and 7809 (para).
Use `exact=True` for complete names or synonyms, `page=2` for the
next page and `offline=True` to reuse a cached page. Preparation records
the choice and both response hashes. See [compound search](COMPOUND_SEARCH.md).

## From a molecule name to a water box

Install the `openff` extra. The first lookup sends the name to PubChem.
Inspect the formula, charge and structure before confirming CID 2519
for neutral caffeine. This example uses one solute, rigid TIP3P water
and an exploratory Gasteiger charge override with Sage.

```pycon
>>> from kidepolku import Ligand, OpenMM, K, fs, g_per_cm3, mol_per_liter, ps
>>> hits = Ligand.search("caffeine")
>>> print(hits)
>>> compound = hits.choose(cid=2519)
>>> print(compound.cid, compound.formula, compound.charge, compound.smiles)
>>> solution = compound.dissolve(
...     confirm_cid=2519,
...     solvent="water",
...     charges="Gasteiger",
...     concentration=0.1 * mol_per_liter,
...     density=1 * g_per_cm3,
...     seed=42,
... )
>>> run = solution.simulate(
...     temperature=300 * K,
...     duration=5 * ps,
...     sample_every=50 * fs,
...     backend=OpenMM(),
... )
>>> print(run.water_count, run.atom_count, run.concentration, run.density)
>>> print(run.directory, run.minimization.status)
>>> print(run.diagnose("temperature"))
```

The box contains 544 water molecules and 1,656 atoms in total.
The actual density reflects integer water counts. The temperature
series includes initial heating and may have no reportable uncertainty.
A prescribed concentration cannot establish solubility or equilibration.

To use AmberTools, set `charges="AM1-BCC"` in the same `dissolve` call.
The local `antechamber` and `sqm` programs must be on PATH. Inspect the
raw and applied charges in `ambertools/charges.csv`. A failed assignment
stops the run. Either charge choice works with either dynamics engine.

To run the prepared solution with local GROMACS, install the `mdanalysis`
extra and `gmx`. OpenMM still prepares the box and checks the energy and
forces at both ends of the GROMACS trajectory.

```pycon
>>> from kidepolku import GROMACS
>>> run = solution.simulate(
...     temperature=300 * K, duration=5 * ps, sample_every=50 * fs, backend=GROMACS()
... )
>>> print(run.engine, run.trajectory, run.temperature[-1])
```

OpenMM uses Langevin dynamics and GROMACS uses velocity rescaling.
The paths will differ. Read GROMACS `run.trr` with `run.tpr`. It lacks
absolute image counters, so `run.read_trajectory()` is available only
for the mapped OpenMM DCD. See the [water box guide](SOLUTION.md)
for setup, xTB preparation and measured differences.

### Salt, pressure and water structure

Add `nacl_pairs=1` to `dissolve` for one additional NaCl pair (0–5).
For a monovalent anion such as acetate choose `counterion="Na+"`.
For a monovalent cation choose `counterion="Cl-"`. Both require
`charges="Gasteiger"`. AM1-BCC is limited here to neutral solutes.
Request NPT with an explicit target pressure. Water analysis requires
the `mdanalysis` extra.

```pycon
>>> from kidepolku import bar, nm
>>> run = solution.simulate(
...     temperature=300 * K,
...     pressure=1 * bar,
...     duration=0.5 * ps,
...     sample_every=50 * fs,
...     backend=OpenMM(),
... )
>>> print(run.pressure[-1], run.volume[-1], run.densities[-1])
>>> water = run.water_structure(
...     edges=[i * 0.01 * nm for i in range(51)],
...     max_distance=0.35 * nm,
...     min_angle_degrees=150,
... )
>>> print(water.rdf.coordination[34], water.hydrogen_bonds[-1])
```

This prints the average number of water oxygen neighbours within 0.35 nm
and the final count of geometric water-to-water hydrogen bonds. Density
and concentration inputs describe the start. NPT changes the volume and
instantaneous pressure can vary widely. Half a picosecond tests execution
only.


## Prepare a public molecule and optimise its geometry

Inspect the identity before confirming CID 180 as neutral acetone.
The first lookup sends the name to PubChem. RDKit builds one geometry
from SMILES. xTB runs locally.

```pycon
>>> from kidepolku import Ligand, XTB
>>> compound = Ligand.from_pubchem("acetone")
>>> print(compound.cid, compound.formula, compound.charge, compound.smiles)
180 C3H6O 0 e CC(=O)C
>>> study = compound.quantum(
...     confirm_cid=180, seed=42, method="GFN2-xTB", charge=0, multiplicity=1
... )
>>> result = study.optimize(backend=XTB())
>>> print(result.energy_change)
-12.6577684606 kJ/mol
```

Open `result.directory / "optimized.xyz"` for the geometry in Å. Use
`result.quantum(method="RHF", basis="6-31G")` for a new single point.
The [xTB guide](XTB.md) covers installation and the offline route.
Local optimisation does not certify a global minimum.

## Inspect a quantum calculation

Run `kidepolku doctor` to list local providers. Previewing a translation
does not run a provider. The example uses PySCF for execution.

```pycon
>>> from kidepolku import Substance, PySCF, NWChem
>>> study = Substance("water").quantum(method="RHF", basis="STO-3G", charge=0, multiplicity=1)
>>> print(study.translate(backend=NWChem()))
>>> result = study.run(backend=PySCF())
>>> print(result.energy)
-196815.495222 kJ/mol
>>> result.export_csv(result.directory / "results.csv")
```

Use `backend=NWChem()` to repeat the same calculation with NWChem.
[Installation, supported names and XYZ inputs](QUANTUM.md) cover fixed
closed-shell molecules. Use this example for electronic energy and forces.
For classical dynamics give either steps or a duration such as
`simulation.run(duration=0.1 * ps, backend=OpenMM())` with a compatible
simulation and a timestep that divides the duration exactly.

## Calculate from an English name

Install the optional OpenFF profile. The [named studies guide](NAMED_STUDIES.md)
lists engine requirements, matching argon runs and precision checks.

```pycon
>>> from kidepolku import OpenMM, Substance
>>> study = Substance("ethanol").single_point(seed=42)
>>> print(study.parameters)
>>> point = study.run(backend=OpenMM())
>>> print(point.energy)
47.9009617325 kJ/mol
```

Replace `OpenMM()` with `LAMMPS()` or `GROMACS()` to repeat the isolated
calculation on that local engine. The other accepted molecular name is
`(S)-butan-2-ol`. Inspect the explicit charge and force-field choices before
running. The short argon dynamics example supports `run.diagnose("temperature")`
on all three engines. New OpenMM LJ runs also support
[`run.read_trajectory().unwrap()`](OPENMM_HANDOFF.md).

## Scope and licences

Use the argon preset or supply your own parameters. LAMMPS, OpenMM and
GROMACS share a classical argon NVE comparison. The FH2 argon example
and small neon checks use LAMMPS. M1 tests a pair and M3 adds a classical
Ne₃ interaction for a three-atom check. The optional 1UBQ example runs
with OpenMM after review. Both neon models support local pressure tensors.
An independent pressure pilot is available. The full campaign and
Green–Kubo viscosity remain planned.

[Apache-2.0](../LICENSE) covers Kidepolku's own code. The external
GPL-2.0-only Ne₃ plugin is neither included nor relicensed. See
[NOTICE](../NOTICE) for attribution of [CC BY 4.0 neon data and documentation](https://doi.org/10.5281/zenodo.22110423).
Records fetched from RCSB PDB, AlphaFold DB, UniProtKB and PubChem keep
their source licences.

## Available now · Prepare an argon simulation in five minutes

From the repository root, install once with `python -m pip install .` in a Python 3.11+ environment. Run the Python blocks in order in one notebook or script. After installation, the first four steps work offline without LAMMPS.

### 1. Give the time step a unit

```python
from kidepolku import fs, ps

step = 2 * fs
print(step.to(ps))  # 0.002 ps
```

### 2. Place 216 neutral atoms

```python
from kidepolku import Atom, Box, System, e, g_per_mol, nm

argon = Atom("Ar", mass=39.948 * g_per_mol, charge=0 * e)
box = Box.cubic(2.2 * nm)
system = System.from_atoms([argon] * 216, box).on_grid((6, 6, 6))
print(system.inspect())
```

Look for 216 atoms and a total charge of `0 e`. Repetition alone would put the atoms on top of each other. The grid gives each atom a starting position.

### 3. Inspect the preset and try one change

```python
from kidepolku import LennardJones

potential = LennardJones.for_substance("argon")
print(potential.parameters)
print(potential.source)
variant = potential.with_parameters(cutoff=0.9 * nm)
print(variant.overrides)
```

The [preset](PRESETS.md) supplies the equation and parameters. The copy keeps the source and records your change. Below we use the original. To test the longer cutoff, pass `potential=variant` instead.

### 4. Check the setup and write the inputs

```python
from kidepolku import K, LAMMPS, NVT, Simulation

simulation = Simulation(
    system=system,
    ensemble=NVT(temperature=85 * K),
    timestep=step,
    seed=42,
    potential=potential,
)
report = simulation.check()
print(report)
if report.status != "ok":
    raise ValueError("Review the findings before continuing.")

backend = LAMMPS()
plan = backend.prepare(simulation, steps=20_000)
print(plan.directory)
```

Open the printed folder. You should see `in.lammps`, `system.data` and `provenance.json`. This is a dry run. The example stops on warnings too. **[OK] does not establish equilibration or validate the model.**

## Optional · Run locally and link a claim to a result

With a trusted [LAMMPS installation](RESEARCHER_QUICKSTART.md) providing `lmp` on your path, call `print(measure())` after defining this function. It prints the path to `study.json` in a fresh run directory.

```python
from kidepolku import Experiment


def measure():
    run = simulation.run(steps=20_000, backend=backend)
    result = run.temperature
    print(result)
    if result.uncertainty is None:
        raise ValueError("Review the sampling and run longer.")
    study = Experiment(
        question="What was the mean sampled temperature?",
        hypothesis="The mean is near 85 K.",
        simulation=simulation,
        run=run,
    )
    study.add_result(result)
    claim = f"The sampled mean was {result.value} ± {result.uncertainty}."
    study.add_claim(claim, evidence=[result])
    print(study.check())
    return study.export_provenance(run.directory / "study.json", run)
```

By default, the estimate excludes the first 20% of steps and uses block means to estimate standard error. Check whether blocks are independent. The claim cites this run's result. It cannot establish that the system reached equilibrium.

## Review correlations and drift in a saved series

**Diagnostics warn. They cannot prove equilibration.** This separate review
leaves the block estimates above unchanged. For the 2 fs argon run, use
`review_pressure("argon-run/log.lammps")` with the actual path to the saved log.
No engine is needed to read the log.

```python
from kidepolku import MPa, diagnose, fs, parse_thermo


def review_pressure(log, *, discard=0):
    rows = parse_thermo(log)
    pressure = [row.pressure.to(MPa) for row in rows]
    times = [row.step * 2 * fs for row in rows]
    report = diagnose(pressure, times=times, discard=discard)
    print(report)
    print(report.g, report.effective_sample_size, report.autocorrelation_time)
    for half in (report.first_half, report.second_half):
        print(half.mean, half.corrected_sem)
    return report
```

For example, one 20,000-step argon run printed every 10 steps. Reviewing
all 2,001 samples gave 7.4759 ± 1.2921 MPa. Calling
`review_pressure("argon-run/log.lammps", discard=401)` explicitly removes
steps 0 through 4000, matching the earlier window. The remaining 1,600
samples gave 7.2881 ± 1.2904 MPa with g = 22.45 and effective N = 71.26.
The naive SEM was only 0.2723 MPa. These are one run's estimates.

- Pass any compatible scalar quantities to `diagnose`, with timestamps
  or a declared uniform interval such as `interval=20*fs`. The first sample
  sets the output unit. Nonfinite, irregular, constant or insufficient data
  are rejected. The minimum retained length is 100 samples.
- For each window, center the data and divide each lag product sum by the
  full sum of squared deviations. Sum positive-index lags up to the first
  nonpositive term after lag 3, excluding that term. The finite-record taper
  is already included. Use `g = max(1, 1 + 2 * sum)`, effective N = N/g and
  correlation time `(g - 1) * interval / 2` excluding zero lag.
  `naive_sem` is the sample SD divided by √N for comparison only.
  `corrected_sem` multiplies it by √g.
- Use `report.uncertainty` for reporting. It is withheld on warnings, even
  when diagnostic SEMs are available. Each half gets its own g. A difference
  above twice the combined SEM (quadrature, ignoring covariance between
  halves) flags possible drift. For a standard normal difference, the
  two-sided tail falls from 31.73% at one SEM to 4.55% at two. Estimated
  SEMs and residual correlations make these approximate benchmarks.
  With seeds 0–999 and 4,096 samples each, false alarms fell from 30.1%
  to 4.6% for independent Gaussian noise and from 31.1% to 4.9% for
  stationary Gaussian AR(1) with ρ = 0.8. The higher threshold can miss
  smaller shifts. The transient control still fails the effective count check.
  Any window reaching the lag cap (half its length or 4096, whichever is
  smaller) or falling below 20 effective samples also blocks reporting.
  Slow tails and trapped states can escape detection.
- Nothing is discarded by default. With `suggest_discard=True`, inspect
  `report.suggested_discard`, an absolute zero-based start or `None`.
  The screen maximizes effective N among unflagged suffixes starting at
  0–75% of the requested window in 5% increments. It can select a quiet
  interval by chance. Decide independently before rerunning with an explicit `discard` count.
  `report.provenance` records the method and half-open sample windows.

## Combine independently seeded replicas

Use complete local Kidepolku LAMMPS directories for classical LJ with
seeded NVE or NVT velocities. For example, call
`review_replicas(["argon-41", "argon-42", "argon-43"], "replicas.json")`.
Keep the source directories in that order. The new JSON file records the
input and output hashes, protocol fingerprint, seed, selected values,
units, V05 diagnostics, warnings and decisions. Recheck it later with
`ReplicaResult.recheck("replicas.json", folders)` without running LAMMPS.

```python
from kidepolku import MPa, Replica, ReplicaResult, combine_replicas


def review_replicas(folders, manifest):
    runs = [Replica(d, "pressure", MPa, start_step=2000) for d in folders]
    result = combine_replicas(runs)
    print(result.mean, result.sem, result.interval95)
    print(result.typical_within_sem, result.outliers, result.warnings)
    result.export_provenance(manifest)
    return ReplicaResult.recheck(manifest, folders)
```

For the argon setup above, seeds 41–43, 10,000 steps and thermo output
every 10 steps, the inclusive window 2000–10000 gave 801 pressures per
replica. Means were 8.5697, 6.2981 and 10.1786 MPa. The equal-weight
mean was 8.3488 MPa, between-replica SEM 1.1256 MPa, 95% Student interval
[3.5056, 13.1920] MPa and median within-run corrected SEM 1.8684 MPa.
**Descriptive only.** All three had too few effective samples in a half
and seed 43 showed possible drift. The median uses diagnostic SEMs even
when V05 withholds reportable uncertainty. Always inspect the warnings.

- Choose `pressure`, `temperature`, `potential_energy`, `kinetic_energy` or
  `total_energy` and an explicit, identical output unit. Compare the system,
  potential, ensemble, temperature, timestep, total steps, engine settings,
  versions, script (velocity seed normalized), observable and start step.
  Matched inputs such as `system.data` are expected. Duplicate seeds, output
  hashes or full series, mismatches and thermo gaps fail even on excluded runs.
  Hashes check consistency with trusted originals. They cannot establish
  independent random streams or authenticate rewritten records.
- Default `start_step=0` uses all saved rows. `keep_every=2` explicitly
  retains alternate rows after checking the complete grid. Both window
  endpoints must survive. This allows different sample counts at identical
  simulated lengths. The mean gives each retained replica one vote.
- For r ≥ 2 independent, approximately normal replica means of comparable
  variance, use sample SD/√r and a two-sided 95% Student interval with
  r−1 degrees of freedom. Below ten replicas the program warns about fragile
  precision. Unequal precision, drift or data-dependent exclusions can
  invalidate coverage. The median within-run SEM is a separate diagnostic.
- With at least three submissions, compare each mean to the other m means
  before exclusions. Divide the absolute difference by the contrast standard
  error `SD(others) * sqrt(1 + 1/m)`. Flag scores above 3, including infinite
  scores for a nonzero difference with zero peer spread. This review rule
  can flag healthy runs, especially with few peers. Nothing is removed
  automatically. Use `combine_replicas(runs, exclude={43: reason})` only with
  an independently justified, nonempty reason. Keep the original manifest
  and export the new decision separately. Both retain all submitted evidence.

## Optional · Inspect public records

Call `inspect_records()` to fetch the records. After a successful fetch, `inspect_records(offline=True)` uses only the local cache.

```python
from kidepolku.bio import Ligand, Protein, UniProt


def inspect_records(offline=False):
    protein = Protein.from_rcsb("1UBQ", offline=offline)
    print(protein.inspect())
    print(protein.assets[0].url, protein.assets[0].sha256)
    predicted = Protein.from_alphafold("P0CG48", offline=offline)
    print(predicted.confidence)
    print(UniProt.fetch("P0CG48", offline=offline).name)
    caffeine = Ligand.from_pubchem("caffeine", offline=offline)
    print(caffeine.formula, caffeine.charge, caffeine.has_3d)
```

Treat [1UBQ](https://www.rcsb.org/structure/1UBQ) (one 76-residue ubiquitin chain) and [P0CG48](https://www.uniprot.org/uniprotkb/P0CG48/entry) (685-residue polyubiquitin-C) as separate examples. Comparing them residue by residue without mapping would be misleading. Records checked 2026-12-19.

- `missing_residues=None` means completeness is unknown.
- Mean pLDDT summarizes local prediction confidence and can hide low-confidence regions.
- PubChem’s `charge` is formal charge in units of `e`. `has_3d` reports conformer availability from metadata.

Check protonation and model compatibility separately. A download alone cannot make a structure simulation-ready.

## Choose alternate positions in a PDB asymmetric unit

Start with a single deposited model in a fixed-column PDB file. For a cached RCSB entry, call
`structure = review_altloc(protein.path)` on the asymmetric unit. Inspect the options before
deciding. Coordinates are in nm, occupancy is a fraction and the crystallographic B-factor
is in nm². Use files where that column really holds B-factors.

```python
import json
from kidepolku.bio import PDBStructure, restore_atom_records


def review_altloc(path):
    structure = PDBStructure.open(path)
    for site in structure.alternates:
        print(
            site.residue,
            site.residue_name,
            site.atom_name,
            site.altloc,
            site.occupancy,
            site.b_factor,
            site.position,
        )
    return structure


def choose_sites(structure, choice):
    selected = structure.choose_altloc(choice)
    mapping = json.dumps(selected.provenance)
    restored = restore_atom_records(selected.records, json.loads(mapping))
    return selected, restored
```

Try this synthetic example from the repository root. Residue keys use
`chain:number[:insertion]`. The final `B` in `A:7:B` is an insertion code.
The example deliberately keeps the lower-occupancy alternatives in both residues.

```pycon
>>> structure = review_altloc("tests/fixtures/trajectory/altloc.pdb")
>>> selected, restored = choose_sites(structure, {"A:7": "B", "A:7:B": "A"})
>>> len(structure.sites), len(structure.alternates), len(selected.sites)
(17, 8, 13)
```

For SER 7, CB at site B has occupancy 0.40, B-factor 0.30 nm² and position
(0.0256, 0.3980, 0.2808) nm. To request A everywhere, use `structure.choose_altloc("A")`.
A label must exist in every affected residue, or supply an explicit choice for each.
Unlabelled atoms are shared. Labelled atoms within a residue must have matching sets
of labels. Each atom's occupancies must sum to at most one. Partial occupancies are preserved.
Missing coordinates, invalid fields and duplicate atom identities raise `BioError`.

Keep `selected.records` as bytes and `selected.provenance` as JSON. The map records the
source file SHA-256, choices, discarded rows and their positions. Restoration checks
both atom-stream hashes and recovers the original `ATOM` and `HETATM` rows byte for byte,
including line endings. Keep the source file for headers and other records.
The caller supplies the asymmetric unit. Biological assembly generation, symmetry mates
and multiple models are refused. This step does no gap filling or protein repair.

## Read a four-site bonded topology

From the repository root, choose a fresh output filename. The [fixture](../tests/fixtures/topology/linear4.json)
is original Kidepolku test data under Apache-2.0. All numbers are synthetic.
They have no force-field calibration.

```python
from kidepolku import Topology


def inspect_topology(path, output):
    topology = Topology.read(path)
    print(topology.counts, topology.total_mass, topology.total_charge)
    for atom in topology.atoms:
        print(atom.id, atom.name, atom.residue_id, atom.mass, atom.charge)
    print(topology.provenance)
    topology.write(output)
    return topology
```

```pycon
>>> example = inspect_topology("tests/fixtures/topology/linear4.json", "copy.json")
```

The atom IDs in file order are **31, 7, 92, 14**. The masses sum to
10.25 + 11.50 + 12.75 + 13.00 = **47.5 g/mol**. The charges sum to
0.500 − 0.250 + 0.125 + 0.625 = **+1 e**.

This reader accepts only `kidepolku.linear4.v1` JSON. The separate `chain` lists positive
atom IDs. It defines which three bonds, two angles and one proper torsion must appear.
Reversing a path identifies the same term. A missing, repeated or unexpected term fails
validation. Each quantity is a pair of number and unit. Harmonic bonds use nm and
kJ/mol/nm², harmonic angles use rad and kJ/mol/rad². A periodic proper torsion has
an amplitude in kJ/mol, a phase in rad and a positive integer periodicity with unit
`"1"`. Use the exact unit strings in the fixture. The reader supplies no defaults.

Export preserves IDs, order, parameter values and units. JSON whitespace and number
spelling may change. The SHA-256 in provenance identifies the actual input bytes.
This step checks local import only. See V09b for the PSF graph comparison and
V10 for separate OpenMM energy controls on this fixture.

## Five rules for writing a study

1. Give every physical value a unit. Counts and seeds are integers.
2. Check before running. Read the suggested fixes.
3. Write down the random seed.
4. Report uncertainty for every result. If it is unavailable, say so.
5. Link every claim to registered evidence.

## Works today · Optional 1UBQ in water

Install with `python -m pip install '.[openmm]'` and cache 1UBQ once with network access.

```bash
python -c 'from kidepolku.bio import Protein; print(Protein.from_rcsb("1UBQ").inspect())'
```

Read the [assumptions](OPENMM.md) before accepting `reviewed=True`. We keep low-occupancy sites 73–76, replace crystal waters and add hydrogens at pH 7 and 0.15 M NaCl. Only chain A of 1UBQ is supported.

```python
from kidepolku import NPT, TIP3P, Amber14, K, OpenMM, ProteinSimulation, bar, fs
from kidepolku.bio import Protein


def protein_study():
    sample = Protein.from_rcsb("1UBQ", offline=True)
    study = ProteinSimulation(
        protein=sample,
        force_field=Amber14(),
        water=TIP3P(),
        ensemble=NPT(300 * K, 1 * bar),
        timestep=2 * fs,
        seed=42,
        nvt_steps=100,
        reviewed=True,
    )
    print(study.check())
    run = study.run(steps=350, backend=OpenMM())
    print(run.temperature, run.pressure, run.density, run.potential_energy)
    return run.trajectory
```

After review, call `print(protein_study())` to locate the DCD in angstroms. This short run cannot establish equilibrium or independence of the blocks.

**Planned** · Other protein structures. Kidepolku cannot submit cluster jobs.

## Read two labelled DCD frames in nm and ps

**An arbitrary research DCD cannot be imported yet.** DCD has no atom labels.
This reader requires a labelled PDB and a trusted [atom-mapping sidecar](../tests/fixtures/trajectory/two.dcd.atoms.json)
from the writer, beside the DCD. The sidecar binds the exact DCD SHA-256 to
the ordered sites and the clock. Copying names from the PDB under review
cannot establish the order. The 1UBQ output above does not include this map.

From the repository root install `python -m pip install -e '.[mdanalysis]'`.
Run this definition and call `read_two_frames()`.

```python
from pathlib import Path
from kidepolku import Trajectory


def read_two_frames(folder="tests/fixtures/trajectory"):
    root = Path(folder)
    trace = Trajectory.open(root / "sites.pdb", root / "two.dcd")
    for frame in trace.frames:
        print(frame.index, frame.step, frame.time, frame.positions[0])
    return trace
```

The first two sites are 10 Å apart in frame 0, exactly 1 nm. The OpenMM
fixture writer used first step 0, a 1 fs step and a stride of 10 steps.
The first saved step is `time_origin_step`. Step zero means 0 ps.
Time in ps is `(time_origin_step + index * stride_steps) * timestep_fs / 1000`,
giving 0 and 0.01 ps. Missing origins and clocks that disagree with the
DCD header are rejected. MDAnalysis is pinned and checked at 2.11.0.
Each snapshot is copied before advancing the reader.

To repeat the independent check, install `python -m pip install -e '.[dev,mdanalysis,mdtraj]'`
and run `python -m pytest -q tests/test_trajectory_units.py::test_mdtraj_reference`.
MDTraj 1.11.2 supplies coordinates in nm and frame ordinals for this DCD.
The test uses the known writer settings for physical time.

**Planned** · Topologies carrying verifiable atom identities linked to the
coordinate order, or an explicit signed mapping declaration. Neither route is available yet.

## Select atoms and align to a reference frame

From the repository root install `python -m pip install -e '.[mdanalysis]'`.
Define the function below, then call `align_example()`. The six sites in this
[synthetic example](../tests/fixtures/trajectory/rigid.pdb) test geometry.
Their residue labels do not imply a realistic peptide structure.

```python
from pathlib import Path
from kidepolku import Trajectory


def align_example(folder="tests/fixtures/trajectory"):
    root = Path(folder)
    trace = Trajectory.open(root / "rigid.pdb", root / "rigid.dcd")
    alanine = trace.select(residue_name="ALA", residue_number=7)
    fit = alanine.and_(trace.select(element="H").not_())
    probe = trace.select(residue_name="GLY", atom_name="CA")
    aligned = trace.align(fit, reference=0)
    print(fit.indices, probe.indices)
    print(aligned.frames[1].positions[probe.indices[0]])
    return aligned
```

The four non-hydrogen sites of ALA 7 determine the fit, with indices
`(0, 1, 2, 3)`. The transformation moves every site. GLY 8 CA at index
`5` stays outside the fit. In frame 1 its position changes from
`(0.7, 1.0, 0.9)` to `(0.5, 0.5, 0.7)` nm. The input stays unchanged.

- Labels match exactly. Multiple criteria mean AND. Use `and_()`, `or_()`
  and `not_()` for intersection, union and complement in topology order.
  For example, `trace.select(atom_name="N").or_(trace.select(atom_name="O"))`
  selects sites 0 and 3. Explicit `trace.select(indices=[5, 1])` preserves
  the supplied order. Atom and frame indices start at zero. Residue numbers
  come from the topology.
- Empty selections, unknown labels, repeated or invalid indices and inconsistent
  identities are rejected. DCD relies on the trusted writer map above. An
  unreported permutation inside an incorrectly labelled export cannot be detected.
- Choose at least three non-collinear sites. Kabsch fits a proper rotation and
  translation with equal weights. `aligned.alignments[-1]` records the selected
  indices and identities, reference frame, method and per-frame transforms.
  For data with image flags, call `unwrap()` first. Aligned Cartesian snapshots
  omit the original periodic box and images.

**Verification** · The [rigid fixture](../tests/test_alignment.py) uses a 90° turn
about z and a translation of (1.2, 0.5, 0.2) nm. Each fitted component must
match the reference within 10⁻¹² nm and MDTraj superpose within 10⁻⁶ nm.
Mass-weighted alignment remains planned.

## Works today · Backbone RMSD

Call `backbone_rmsd()` from the repository root with the MDAnalysis extra
installed. The synthetic ALA–GLY–ALA fixture has 12 sites, a trusted DCD
map and explicit image flags. Always call `unwrap()` first when flags are
present. Without flags you must supply physically continuous coordinates.

```python
from pathlib import Path
from kidepolku import Trajectory


def backbone_rmsd(folder="tests/fixtures/trajectory"):
    root = Path(folder)
    trace = Trajectory.open(root / "backbone.pdb", root / "backbone.dcd").unwrap()
    backbone = (
        trace.select(atom_name="N")
        .or_(trace.select(atom_name="CA"))
        .or_(trace.select(atom_name="C"))
        .or_(trace.select(atom_name="O"))
    )
    result = trace.rmsd(backbone, reference=0, align=True)
    for time, value in zip(result.times, result.values):
        print(time, value)
    if result.summary is not None:
        print(result.summary)
    else:
        print(result.warnings)
    return result
```

- Choose `align=True` to fit the selected atoms to frame 0 by a proper
  Kabsch rotation and translation before measuring those same sites.
  Change `reference` to select another zero-based frame. Use `align=False`
  to measure the current coordinates directly, retaining any earlier fit.
  Neither mode mutates the input. The method is the square root of the
  sum of squared Cartesian distances divided by the number of sites.
  All sites have equal weight.
- The identical frames give exactly zero. At 0.02 ps, rigid motion gives
  0.825631 nm before fitting and less than 10⁻¹² nm after. At 0.03 ps,
  moving one oxygen by 0.5 nm gives 0.144338 nm before fitting and
  0.129560 nm after. The mirror retains 0.050992 nm after fitting.
- Five frames give a short-series warning and `summary=None`. A constant
  window also precludes inference. For 100 or more regularly sampled frames,
  `result.summary` uses the correlation review above on all values, including
  the reference frame. Check `summary.uncertainty` before quoting a mean
  with a SEM. Warnings can withhold it. A plateau cannot prove equilibration.
  `result.provenance` records the identities, reference, fit decision,
  previous transforms, input hashes and diagnostic window.

## Works today · Three local argon engines

Install all three engines locally, then call `compare_argon()`. Only the initial temperature is set. The cell, shifted neutral model and velocities match. There is no thermostat or barostat. Inspect the [native files and limits](GROMACS.md).

```python
from kidepolku import GROMACS, NVE


def compare_argon():
    common = Simulation(
        system=system,
        ensemble=NVE(initial_temperature=85 * K, shared_velocities=True),
        timestep=1 * fs,
        seed=42,
        potential=potential,
    )
    for engine in (
        LAMMPS(thermo_every=1, dump_every=1, block_size=10),
        OpenMM(),
        GROMACS(),
    ):
        print(common.check(engine))
        result = common.run(steps=100, backend=engine)
        print(result.temperature, result.pressure, result.total_energy, result.directory)
```

## Works today · A fixed-temperature FH2 pair in LAMMPS

Use the 216-site argon system from step 2. Run the block, then call
`print(fh_argon())` with `lmp` installed. It prints the table path.
The cutoff change demonstrates an override. The run uses the original
preset. The fixed 85 K in the correction must match the thermostat target.

```python
from kidepolku import FeynmanHibbsLennardJones


def fh_argon():
    potential = FeynmanHibbsLennardJones.for_substance("argon", temperature=85 * K, order=2)
    print(potential.parameters)
    print(potential.source)
    print(potential.with_parameters(cutoff=0.9 * nm).overrides)
    study = Simulation(system, NVT(85 * K), 2 * fs, 42, potential)
    engine = LAMMPS()
    checks = study.check(engine)
    if checks.status != "ok":
        raise ValueError(str(checks))
    run = study.run(steps=20_000, backend=engine)
    print(run.temperature, run.pressure, run.potential_energy)
    return run.directory / "fh2.table"
```

Here `order=2` includes the term proportional to ℏ². Inspect the
[formula and limits](FEYNMAN_HIBBS.md). The energy describes the effective
model. It cannot be interpreted directly as quantum internal energy.

**Not available** · Higher orders and FH2 on OpenMM or GROMACS are rejected.

## Works today · A neon M1 pair in LAMMPS

With the package installed and `lmp` on PATH, run the definition and then
`print(neon_pair())` to see the output directory. To inspect the table and
inputs without an engine, replace the run line and the rest of the function
with `return engine.prepare(study, steps=10).directory`.

```python
from kidepolku import (
    K,
    LAMMPS,
    NVT,
    Atom,
    Box,
    NeonHellmann2021,
    Simulation,
    System,
    Thermostat,
    angstrom,
    e,
    fs,
    nm,
)


def neon_pair():
    potential = NeonHellmann2021.feynman_hibbs(temperature=30.26 * K)
    print(potential.parameters)
    print(potential.source)
    print(potential.pair_energy(3.2 * angstrom))
    print(potential.pair_force(3.2 * angstrom))
    atoms = [
        Atom("Ne", (x * angstrom, 1 * nm, 1 * nm), charge=0 * e, mass=potential.mass)
        for x in (0, 3.2)
    ]
    system = System.from_atoms(atoms, Box.cubic(4 * nm))
    bath = NVT(potential.temperature, Thermostat(100 * fs))
    study = Simulation(system, bath, 0.5 * fs, 42, potential)
    engine = LAMMPS(forces=True, thermo_every=1, dump_every=1)
    print(study.check(engine))
    run = study.run(steps=10, backend=engine)
    print(run.thermo[0].potential_energy, run.trajectory[0].forces)
    return run.directory
```

The included M1 table applies only at 30.26 K. An energy jump near
1.2 Å requires a guard that stops dynamics below 1.21 Å. Review the
table warnings in `screen.txt` and the [verification limits](NEON_M1.md).
Ten steps for two atoms cannot estimate uncertainty or bulk properties.

## Works today · M3 with the external Ne₃ plugin

Use a compatible local `lmp` and the original [reviewer plugin directory](NEON_M3.md).
After defining the function, run `print(neon_trimer("plugin"))` from the
directory containing that folder. This uses the package's three-atom
geometry. For M1 alone, change `three_body=True` to `False` and print
`row.potential_energy` instead of the component fields.

```python
from kidepolku import (
    K,
    LAMMPS,
    NVT,
    Atom,
    Box,
    NeonHellmann2021,
    Simulation,
    System,
    Thermostat,
    angstrom,
    e,
    fs,
    nm,
)


def neon_trimer(plugin_dir):
    potential = NeonHellmann2021.feynman_hibbs(temperature=30.26 * K, three_body=True)
    print(potential.parameters)
    print(potential.source)
    xy = [(0, 0), (3, 0), (0.875, 3.3888604279314896)]
    atoms = [
        Atom("Ne", (x * angstrom, y * angstrom, 0 * angstrom), 0 * e, potential.mass)
        for x, y in xy
    ]
    system = System.from_atoms(atoms, Box.cubic(5 * nm))
    bath = NVT(potential.temperature, Thermostat(100 * fs))
    study = Simulation(system, bath, 0.5 * fs, 42, potential)
    engine = LAMMPS(neon_plugin=plugin_dir, forces=True, thermo_every=1, dump_every=1)
    print(study.check(engine))
    run = study.run(steps=10, backend=engine)
    row = run.thermo[0]
    print(row.pair_energy, row.damped_atm_energy, row.short_range_energy)
    return run.directory
```

Only the pair has FH2. Use NVT at 30.26 K and box sides above 40 Å.
The 1.21 Å guard stays active. Ten steps cannot estimate statistical
uncertainty. OpenMM and GROMACS reject M3.

## Works today · Neon stress in LAMMPS

Call `run = neon_stress()` for M1. For M3 use
`run = neon_stress(three_body=True, plugin_dir="plugin")` with the original
plugin. Five integration steps of 0.5 fs give one instantaneous sample
every 2.5 fs. The first sample is at step zero.

```python
from kidepolku import (
    K,
    LAMMPS,
    NVT,
    Atom,
    Box,
    NeonHellmann2021,
    Simulation,
    System,
    Thermostat,
    angstrom,
    e,
    fs,
    nm,
)


def neon_stress(*, three_body=False, plugin_dir=None):
    potential = NeonHellmann2021.feynman_hibbs(temperature=30.26 * K, three_body=three_body)
    h = 3.3888604279314896
    xyz = [(20, 20, 20), (23, 20, 20), (20.875, 20 + 0.8 * h, 20 + 0.6 * h)]
    atoms = [
        Atom("Ne", (x * angstrom, y * angstrom, z * angstrom), 0 * e, potential.mass)
        for x, y, z in xyz
    ]
    system = System.from_atoms(atoms, Box.cubic(5 * nm))
    bath = NVT(potential.temperature, Thermostat(100 * fs))
    simulation = Simulation(system, bath, 0.5 * fs, 42, potential)
    study = simulation.sample_stress(every=5)
    engine = LAMMPS(neon_plugin=plugin_dir, dump_every=5, velocities=True, forces=True)
    run = study.run(steps=20, backend=engine)
    for row in run.stress:
        print(row.time, row.pressure, row.total.xy, row.kinetic.xy, row.pair.xy)
        if row.three_body is not None:
            print(row.three_body.xy, row.damped_atm.xy, row.short_range.xy)
    print(run.directory)
    return run
```

Inspect `run.stress[0].total.matrix` for the symmetric 3 × 3 pressure
tensor in MPa. Compression is positive. For tensile-positive Cauchy
stress, negate each entry. The raw `stress.dat` uses atm. Read
`in.lammps` and `provenance.json` in the same folder. The 1.21 Å
guard remains active. OpenMM and GROMACS reject this request.

This short NVT run checks [tensor identities](NEON_STRESS.md). Its
cadence matches the article's NVE stream. The article's NVT pressure
sampling interval was 50 fs. The short run cannot estimate a liquid
pressure or uncertainty. Use the separate pressure protocol below.

## Independent neon pressure pilot

With local LAMMPS, call `p10_pressure()` to generate a disordered P10
candidate, run continuous NVT at 30.26 K and sample the pressure tensor
every 50 fs. This M1 pilot takes several minutes on one CPU.

```python
from kidepolku import LAMMPS, NeonLiquid, g_per_cm3, ps


def p10_pressure():
    liquid = NeonLiquid(density=1.20894944082 * g_per_cm3, atoms=1100, seed=940038)
    result = liquid.measure_pressure(
        backend=LAMMPS(), equilibration=1 * ps, window=2.5 * ps, block_samples=10
    )
    print(result.density, result.temperature, result.minimum_distance)
    print(result.pressure, result.standard_error)
    return result.run.directory
```

Read `pressure.json` for the inclusive mean of 51 samples and a provisional
standard error from five blocks. Inspect `minimum.dat` for the closest
pair at every step. The 1.21 Å guard stays active. The small pilot
cannot establish equilibration or reproduce the article.

For M3, use a larger box. For example, create
`NeonLiquid(1.20894944082 * g_per_cm3, atoms=4000, seed=941038, three_body=True)`
and pass `LAMMPS(neon_plugin="plugin")` to `measure_pressure`.
With the default durations this is an expensive 100 ps run. Review
[the timing, independent starts and Slurm instructions](NEON_PRESSURE.md)
before launching. OpenMM and GROMACS do not support this protocol.

## V09b · Cross-read the frozen graph

Install the mdanalysis extra. The original Apache-2.0 PSF uses one-based slots and K-prefixed source IDs. Check the exact atom order, residue, mass, charge and paths against the JSON. PSF supplies no energy parameters.

```pycon
>>> from kidepolku import Topology
>>> t = Topology.read("tests/fixtures/topology/linear4.json")
>>> t.check_graph("tests/fixtures/topology/linear4.psf")["ids"]
(31, 7, 92, 14)
```

## V10 · Audit one internal coordinate

Use the ordered IDs from linear4. Harmonic energy is ½kΔx² and the proper torsion is k[1 + cos(nφ − phase)]. Angles require `rad`. The result reports dU/dx in kJ/mol per nm or rad. This derivative is along the coordinate. OpenMM Reference is a test only.

```pycon
>>> from kidepolku import Topology, nm, rad
>>> t = Topology.read("tests/fixtures/topology/linear4.json")
>>> t.audit_term((31, 7), at=0.20 * nm).energy
1.5 kJ/mol
>>> t.audit_term(t.chain, at=1.5 * rad).gradient
```

## V11 · Audit the six pair exceptions

The Apache-2.0 synthetic pairs.json declares Lorentz–Berthelot mixing, five excluded pairs and one scaled pair. Arithmetic σ and geometric ε apply before LJ scaling. Charge scaling applies to the product. OpenMM is an independent test only.

```pycon
>>> from kidepolku import Topology
>>> t = Topology.read("tests/fixtures/topology/linear4.json")
>>> p = t.audit_pairs("tests/fixtures/topology/pairs.json").one_four
>>> p.lj_scale, p.electrostatic_scale
(0.5, 0.8)
```

## V12 · Check the cutoff policy

For the shifted Ar pair the inward limit of the radial force is nonzero. The energy offset is constant inside. At and beyond the cutoff both quantities returned by the pair model are zero. No switching or tail correction.

```pycon
>>> from kidepolku import LennardJones
>>> audit = LennardJones.for_substance("argon").audit_cutoff(tail=False)
>>> audit.energy_offset, audit.inside_force
```

## V13 · Read the OpenMM minimization stop

On a protein run, inspect the physical force component RMS in kJ/mol/nm, last objective RMS and iteration counts per pass. A constrained cap or an unverified stop cannot certify convergence. On a synthetic unconstrained trap the one-step cap gives 26.92515 and seven iterations reach 0.00001027 against a 0.0001 tolerance.

```pycon
>>> run.minimization.status
>>> run.minimization.force_rms
>>> run.minimization.passes
```

## V14a · Check the argon temperature bath

Starting with the 216-site argon() in examples/compare_engines.py, use an explicit single System group. The seeded zero-momentum draw starts at 85 K. The bath acts every step. GROMACS grompp must echo v-rescale, 0.1 ps, seed 42, fixed volume and 645 degrees of freedom. Inspect mdout.mdp, grompp.txt and the hashed TPR before integration.

```pycon
>>> from dataclasses import replace
>>> from kidepolku import GROMACS, NVT, Thermostat, K, fs
>>> bath = replace(argon(), ensemble=NVT(85 * K, Thermostat(100 * fs)))
>>> folder = GROMACS().prepare_v_rescale(bath, 20, group="System")
```

## V14b · Run the checked NVT profile

Use bath from V14a. The local CPU run stores all 21 records in thermo.csv and keeps run.trr. With GROMACS 2025.2 mixed precision the temperature changed from 84.99998 to 83.10931 K over 20 fs. A separate MDP and topology with the same starting GRO agree within 0.0001 in each native unit. This tests execution only. The series is too short to establish a distribution or uncertainty.

```pycon
>>> run = GROMACS().run_v_rescale(bath, 20, group="System")
>>> run.directory / "thermo.csv"
```

## Argon NVT with OpenMM

From the checkout, install the OpenMM extra and run
`python examples/openmm_argon_nvt.py` or use the following from the root.
The 216 neutral Ar sites start at 85 K with a 2 fs step. An explicit
100 fs thermostat time gives 10/ps friction. Plain `OpenMM()` keeps
the NVE route for monatomic LJ.

```pycon
>>> from examples.openmm_argon_nvt import argon_bath
>>> from kidepolku import OpenMM, ps
>>> study = argon_bath()
>>> backend = OpenMM.langevin_middle(every=25)
>>> print(study.check(backend))
>>> run = study.run(duration=64 * ps, backend=backend)
>>> review = run.diagnose("temperature", discard=161)
>>> print(review.mean, review.uncertainty, review.warnings)
```

Every 25 steps gives 50 fs between samples. Discarding 161 measurements
excludes step zero through 8 ps. The [mapped trajectory](OPENMM_HANDOFF.md#argon-at-fixed-temperature)
stores positions at the reporting clock. The temperature removes translation
from half-step velocities for measurement only. Pressure and total energy mix
different time levels. Seed 42 flagged possible drift in the original 32 ps
window. The 64 ps diagnostic gave 85.064 ± 0.177 K on OpenMM 8.6.1 CPU.
The [five new starts](../developer/benchmarks/M27.md#openmm-langevin-middle-extension)
gave 85.108 ± 0.083 K (SEM across replicas). Neither check proves equilibration.

## V15a · Inspect an isotropic pressure proposal

Use the same argon cell with a v-rescale bath. This synthetic control sets a 2 ps barostat time, 1 bar target and isotropic C-rescale every five steps. The test compressibility 0.0001 per bar is an illustrative input without a materials claim. This call verifies the processed MDP only.

```pycon
>>> from kidepolku import NPT, Barostat, IsotropicCRescale, ps, bar
>>> cell = replace(bath, ensemble=NPT(85 * K, 1 * bar, Thermostat(100 * fs), Barostat(2 * ps)))
>>> coupling = IsotropicCRescale(compressibility=0.0001 / bar, every=5)
>>> folder = GROMACS().prepare_v_rescale(cell, 20, group="System", pressure=coupling)
```

## V15b · Inspect the short NPT trace

On the V15a control, GROMACS 2025.2 changed volume from 10.6480 to 10.6743 nm³. Density reconstructed independently from the TRR boxes and 216 argon masses differed by less than 0.001 kg/m³ in all 21 records. Inspect cell.xvg. A constant volume fails this smoke check. No equilibrium, density prediction or equivalence to the OpenMM protein MC barostat follows.

```pycon
>>> run = GROMACS().run_v_rescale(cell, 20, group="System", pressure=coupling)
>>> run.cells[-1].volume, run.cells[-1].density
```

## V16a · Resume a frozen NVE control

Use argon() from examples/compare_engines.py. This mixed-precision, single-rank route fixes 216 Ar sites, seed 42, 85 K initial draw, 1 fs, 40 steps and a pause at 20. Retain the checkpoint object and its trusted manifest hash. The same executable and version must read the same native inputs, state and outputs. Resume appends to copies in a fresh directory. No cross-version restart.

```pycon
>>> saved = GROMACS().pause_nve(argon(), 40, after=20)
>>> continued = saved.resume(argon(), backend=GROMACS())
```

## V16b · Check the restart boundary

Against a continuous run of V16a, require exactly steps 0–40 and compare all five instantaneous observables. The measured maximum differences were zero on this CPU. See the [precision limits](GROMACS.md). An extra copy of step 20 invalidates the trace even when rehashed.

```pycon
>>> whole = argon().run(40, backend=GROMACS())
>>> comparison = saved.check_continuity(continuous=whole, continued=continued)
>>> comparison.total_energy
```

## V17 · Check a periodic position spring

An isolated single-point OpenMM Reference calculation writes system.xml and state.xml. With the nearest displacement −0.2 nm, half the spring constant times squared displacement gives 2 kJ/mol and force +20 kJ/mol/nm. The anchor stays fixed in Cartesian coordinates. Half-box ties are refused. No dynamics or moving cell.

```pycon
>>> from kidepolku import OpenMM, Atom, Box, nm, g_per_mol, kJ_per_mol
>>> site = Atom("Ar", (1.9 * nm, 0.2 * nm, 0.3 * nm), mass=39.948 * g_per_mol)
>>> spring = 100 * kJ_per_mol / nm**2
>>> reading = OpenMM().restrain_position(
...     site, reference=(0.1 * nm, 0.2 * nm, 0.3 * nm), spring=spring, box=Box.cubic(2 * nm)
... )
>>> reading.energy, reading.forces
```

## V18 · Check a harmonic separation bias

This GROMACS step-zero control places two neutral, noninteracting Ar sites along x in a 2 nm cell. Only the harmonic pull acts. A 0.3 nm target at 0.5 nm separation gives +20 and −20 kJ/mol/nm. The measured residual at the target is about 5.4e-7 kJ/mol/nm. No multi-site groups or free-energy inference.

```pycon
>>> from kidepolku import GROMACS, nm, kJ_per_mol
>>> pull = GROMACS().restrain_distance(
...     separation=0.5 * nm, target=0.3 * nm, spring=100 * kJ_per_mol / nm**2
... )
>>> pull.energy, pull.forces_x
```

## V19 · Read initial pair forces

Use a two-site shared-velocity NVE argon simulation. GROMACS and MDAnalysis read the step-zero TRR in nm with force in kJ/mol/nm. The generated GRO IDs and initial positions establish order. The energy covers the whole cell. At 0.4 nm site 2 feels −5.434869 along x. No arbitrary TRR import.

```pycon
>>> from kidepolku import (
...     GROMACS,
...     Atom,
...     Box,
...     NVE,
...     K,
...     e,
...     fs,
...     g_per_mol,
...     nm,
...     System,
...     Simulation,
...     LennardJones,
... )
>>> sites = [
...     Atom("Ar", (x * nm, 1 * nm, 1 * nm), 0 * e, 39.948 * g_per_mol) for x in (0.25, 0.65)
... ]
>>> pair = Simulation(
...     System.from_atoms(sites, Box.cubic(2 * nm)),
...     NVE(initial_temperature=85 * K, shared_velocities=True),
...     1 * fs,
...     42,
...     LennardJones.for_substance("argon"),
... )
>>> GROMACS().energy_forces(pair).forces
```

## V20 · Measure fitted fluctuations

For the first four frames of tests/fixtures/trajectory/backbone.dcd, fit sites 0–10 and measure the last oxygen. A single 0.5 nm displacement gives 0.21650635 nm RMSF around its time mean, dividing by four. Recentered two-frame blocks give 0 and 0.25 nm. These are diagnostics without an independence claim. Supply whole coordinates.

```pycon
>>> from dataclasses import replace
>>> from kidepolku import Trajectory
>>> trace = Trajectory.open("backbone.pdb", "backbone.dcd").unwrap()
>>> four = replace(trace, frames=trace.frames[:4])
>>> oxygen = four.select(indices=[11])
>>> profile = four.rmsf(oxygen, fit=oxygen.not_(), block_size=2)
>>> profile.values
```

## V21 · Measure a mass-weighted radius

On the V20 backbone trace confirm the sites are whole before computing the radius around each frame's mass centre. Mass keys are PDB serials, selection indices start at zero. Explicit illustrative 14 and 12 g/mol give 0.07050116 nm. Five frames give no reliable uncertainty. Check warnings.

```pycon
>>> from kidepolku import g_per_mol
>>> size = trace.gyration(
...     trace.select(indices=[1, 0]), masses={1: 14 * g_per_mol, 2: 12 * g_per_mol}, whole=True
... )
>>> size.mean, size.warnings
```

## V22 · Count periodic contacts

Use sites.pdb and crossing.dcd from tests/fixtures/trajectory. Each unordered pair counts once per frame, strictly below 1.3 nm using the nearest orthorhombic image. This is a geometric threshold, not a force cutoff. Optionally exclude equal chain and residue numbers. Pair fractions for (0,1), (0,2), (1,2) are 0.4, 0, 0.6 in five frames. No independent-sample error estimate.

```pycon
>>> from kidepolku import Trajectory, nm
>>> path = Trajectory.open("sites.pdb", "crossing.dcd")
>>> sites = path.select(indices=[0, 1, 2])
>>> report = path.contacts(sites, sites, 1.3 * nm, exclude_same_residue=True)
>>> report.pairs, report.occupancy
```

## V23 · Inspect an assigned hydrogen bond

In the synthetic events files under tests/fixtures/trajectory, use original PDB serials and verify D–H connectivity. Choose nearest H and A relative to D. Require D–A strictly below 0.35 nm and D–H–A at H above 150 degrees. One of three frames passes. Inspect failed criteria too. No chemical perception, force-field or lifetime claim.

```pycon
>>> from kidepolku import Trajectory, Topology, nm
>>> geometry = Trajectory.open("events.pdb", "events.dcd")
>>> events = geometry.hbonds(
...     Topology.read("events.json"),
...     donor=7,
...     hydrogen=31,
...     acceptor=14,
...     max_distance=0.35 * nm,
...     min_angle_degrees=150,
... )
>>> events.events, events.occupancy
```

## V24 · Count single-element radial shells

In the V23 geometry the oxygen pair contributes one count to each shell. Use [lower, upper) edges up to half the shortest side. Divide counts by the sum of N(N−1) times shell volume over twice the box volume in each frame. Only self pairs are excluded. Cumulative neighbours reach 1. This tiny geometric test gives no bulk-fluid estimate.

```pycon
>>> rdf = geometry.rdf(geometry.select(element="O"), edges=[x * nm for x in (0, 0.3, 0.4, 0.6)])
>>> rdf.counts, rdf.values, rdf.coordination
```

## V25 · Screen a diffusion window

Use independently seeded unwrapped 3D paths with matching clocks, fixed boxes and no fit. Keep lab drift explicitly. Justify negligible drift and an inclusive lag window up to N/4. The mean MSD log slope must fall in [0.8, 1.2], a screen only. Fit each path with an intercept and divide slope by six. Use the between-path Student interval. The test walks give 0.005171 ± 0.000127 nm²/ps (SEM) against 0.005. Independence remains the researcher's responsibility.

```pycon
>>> from kidepolku import diffusion
>>> # walks maps independent seeds to unwrapped trajectories, as in tests/test_diffusion.py
>>> result = diffusion(
...     walks,
...     walks[100].select(indices=[0]),
...     fit_lags=(1, 16),
...     drift="retain",
...     justification="Mean-zero random walks, fixed short lags",
... )
>>> result.mean, result.interval95
```

## V26 · Review an explicit SDF

Install the rdkit extra. Check the original [control](LIGAND_CONTROL.md) with 15 mapped sites, 14 bonds and S at map 2. Unresolved or opposite stereo, missing maps and invalid valence fail. The neutral C4H10O graph has no implied partial charges or parameter assignment.

```pycon
>>> from kidepolku.bio import Ligand
>>> ligand = Ligand.review_sdf("tests/fixtures/ligand/butanol.sdf")
>>> ligand.formula, ligand.charge, ligand.stereo
```

## V27 · Generate one starting geometry

Use the V26 graph. The native conformer.sdf is in Å and positions are in nm. For seed 42 the first site is (−0.11463, −0.10973, −0.00759) nm. Recheck S from 3D coordinates. Embedding failure stops the request. This is one initial geometry without a pose or population claim.

```pycon
>>> shape = ligand.conformer(seed=42)
>>> shape.positions[0], shape.sdf_sha256
```

## V28 · Assign the reviewed graph charges

Request Gasteiger explicitly. RDKit 2025.9.6 uses 12 iterations and no conformer. Inspect charges.csv by atom map. Oxygen has −0.39343009 e. The unmodified sum is within 1e-10 e of zero. This is a graph control without a force-field accuracy claim.

```pycon
>>> charges = ligand.charges(method="Gasteiger")
>>> charges.total, charges.csv_sha256
```

## V29a · Audit the OpenFF assignment

With the openff extra, inspect ledger.json. The [pinned control](LIGAND_CONTROL.md) uses Sage 2.2.1 unconstrained valence and LJ with the explicit V28 Gasteiger override. Check 15 sites, 14 bonds, 25 angles, 30 proper paths and 105 pair scales. This hybrid control makes no validated force-field claim.

```pycon
>>> model = charges.parameterize(force_field="openff_unconstrained-2.2.1.offxml")
>>> model.counts, model.ledger_sha256
```

## V29b · Check an isolated single point

Combine the V27 shape and V29a assignment on OpenMM Reference. The [seed-42 comparison](LIGAND_CONTROL.md) gives 71.54309909 kJ/mol. All 45 force components agree with independent scalar derivatives within 0.0001 kJ/mol/nm. The generated system.xml and state.xml are local. No binding inference.

```pycon
>>> from kidepolku import OpenMM
>>> point = OpenMM().isolated_ligand(model, shape)
>>> point.energy, point.forces[0]
```

## V30 · Bind a registered estimate

For a completed NVT LAMMPS run with a resolved pressure error, register the actual result. The estimate comes from log.lammps. The separate evidence JSON links the trajectory, original export, sampling, stage and claim by digest or registered ID. A copied result or another run fails. Use a new filename. Hashes check consistency, without authenticating the author.

```pycon
>>> from kidepolku import Experiment
>>> study = Experiment("Pressure?", "Finite pressure.", simulation, run=run)
>>> study.add_result(run.pressure)
>>> study.add_claim("Pressure was recorded.", [run.pressure])
>>> study.export_evidence(run.pressure, "pressure-evidence.json", stage="NVT")
```

## V31 · Recheck three argon runs offline

Use the simulation and run directories from examples/compare_engines.py. Require the shared NVE input, 100 steps and matching sampling. Keep the returned digest separately. Later construct ArgonManifest(path, digest) and check every boolean before accepting a comparison. The manifest contains coordinates and settings but no local paths. It verifies artifact consistency, without certifying physical equivalence.

```pycon
>>> from pathlib import Path
>>> from kidepolku import ArgonManifest
>>> folders = {name: Path(name) for name in ("LAMMPS", "OpenMM", "GROMACS")}
>>> pin = ArgonManifest.create(simulation, "inventory.json", directories=folders)
>>> pin.sha256, pin.recheck(folders)
```

## V32 · Check the candidate scope offline

The packaged candidate.json records the 80 roadmap dispositions and named profiles with evidence hashes at the tested revision. local-test describes a fixture, without probing your environment. Slurm is dry-run only. MPI is experimental pending real scheduler and plugin evidence. There is no submission action.

```pycon
>>> from kidepolku import capability
>>> capability("preflight").limit
>>> capability("mpi").status
>>> capability("argon").evidence
```

## V33 · Inspect the local verification report

The [V32 snapshot report](CANDIDATE_VERIFICATION.md) links 14 profiles to their limits. Its 741 tests passed in the full environment and across ten isolated jobs, with overlapping checks counted once. A local pass gives no evidence of deployment or independent researcher use.

```pycon
>>> from kidepolku import capability
>>> capability("ligand").providers
>>> capability("ligand").manifest_sha256
```

## V34 · Read the release decision

[v1.0 is on hold](RELEASE_DECISION.md). Zero independent trials are available. The profiles below describe local evidence and an experimental route. Check the limits before reuse. No deployment, publication or participant outcome is implied.

```pycon
>>> from kidepolku import capability
>>> capability("argon").limit
>>> capability("mpi").status
```
