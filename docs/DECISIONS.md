# Decisions and trade-offs

## 1. Keep the researcher in Python

Use Python 3.11+ with composition and small structural protocols. A script and notebook share the same constructors. Ordinary Python makes adoption easier, but the CLI must execute trusted code. Static inference cannot cover arbitrary Python. Start by measuring where runtime feedback is too late. The 90/10 target requires evidence from new users.

The original prototype was unavailable. The [audit](AUDIT.md) distinguishes recovered behavior from verified source reuse. Diagnostics are in English like the package and docs. Stable rule codes allow a later Arabic message catalog without duplicating scientific logic.

## 2. Limit the dependency surface

There are zero runtime dependencies outside Python. A short scalar implementation keeps the initial install small on HPC and makes the unit rules inspectable. It supports finite numbers, integer powers, multiplicative units and decimal scales. There are no offsets, arbitrary physical constants, NumPy broadcasting or uncertainty propagation. Evaluate Pint or an existing engine's units before widening that scope. The small implementation still needs reference tests.

| Tool | Scope and reason |
| --- | --- |
| setuptools | PEP 517 build backend, source layout, package metadata and editable installs |
| pytest | Development only. Fixtures and parametrization cover rule matrices and CLI behavior |
| Ruff | Development only. One tool for formatting, imports, lint and public docstring checks |
| mypy | Development only. Strict Python type checking of package, examples and tests |
| build | Development only. Build a source distribution and then a wheel from it to expose packaging gaps |

Python itself supplies JSON, dataclasses, file hashes, CLI parsing, timestamps, arithmetic and neighbor binning. An external engine should be an optional extra with an isolated adapter.

## 3. Preserve physical distinctions

Dimensions track length, mass, time, temperature, amount of substance and elementary charge. `kJ / mol` and `g / mol` are compound units. A per-mole quantity cannot silently become a per-cell quantity. Converting between the two requires a stated physical convention. Quantities retain the chosen display unit for sums and differences. Unit conversion rescales the decimal representation before returning a float. Use tolerances for arithmetic with floats. Comparisons including equality reject incompatible quantities.

A bare number lacks physical context. A correct-looking but incorrectly labeled number may escape all dimensional checks. Mislabeling a length by a factor of ten changes a volume by a factor of a thousand. The demo asks users to inspect both length and number density. The package does not guess the intended phase or universal density bounds.

## 4. Separate the molecule template from placement

The initial sketch used `System([water] * 1000, box)`. This duplicates one position a thousand times. Preserving positions allows us to find bad imported coordinates. The example explicitly calls `.on_grid((10, 10, 10))` for predictable geometry. A grid with aligned molecular dipoles is a poor starting model for equilibrated bulk liquid. A later workflow needs a tested packing tool and relaxation.

Standard XYZ omits charges, bonds, cell and units. The reader assumes angstroms unless told otherwise, requires one frame and four fields per atom, checks symbol syntax and rejects nonfinite coordinates. It does not infer a periodic table identity or topology. One missing charge makes the total unknown. The example verifies atom order and declares partial charges explicitly. These values alone do not define a force field.

## 5. Treat warnings as prompts to investigate

| Rule | Current choice | Scientific limit |
| --- | --- | --- |
| Overlap | Error below 0.05 nm, configurable. Distances within a relative tolerance of 1e-12 of the cutoff count as equal | This is a geometric screen. Bond lengths, constraints, virtual sites and species need model-specific criteria |
| Net charge | Warn if unknown or absolute total exceeds 1e-6 e | Charged cells may be intentional. Review long-range electrostatics and neutralization |
| Timestep | Error if nonpositive. Warn above 1 fs if any H atom is present, otherwise above 2 fs | Frequencies, mass repartitioning, constraints and integrators decide stability. A short energy-drift test is still needed |
| NVT and NPT | Require positive absolute temperature and bath control. NPT also requires pressure control and a variable box | Bath objects declare intent only. Nonpositive pressure is flagged for review because negative pressure can be intentional |
| Seed | Warn when absent. Reject negative, non-integer or boolean seeds | The adapter must later validate engine-specific ranges and streams. A seed cannot guarantee identical parallel trajectories |

## 6. Keep Local and Slurm planning separate from execution

`Simulation.run(steps, backend)` returns a `DryRun` for Local and Slurm. Explicit LAMMPS execution is described below. Use `plan.script` in place of `trajectory.pressure.mean()`. Supplying a potential does not run its methods. The core cannot infer engine defaults, constraints or the cost of 100,000 steps. The Slurm template prints a fixed message only. Resource values mirror the requested example and carry no performance recommendation.

The account is always `project_XXXXXXX`. Nodes must be positive integers. Wall time accepts HH:MM:SS with two hour digits and a positive duration. Partition labels `small` and `large` are Puhti-style suggestions for one and multiple nodes. Site policy, module availability, CPU binding, memory, queue limits and account authorization must be rechecked against current CSC documentation before designing submission. `bash -n` checks shell syntax only. No cluster was contacted.

## 7. Make incomplete research visible

Use `Result(name, value, uncertainty, uncertainty_note)` and pass that object to `add_result` and `add_claim`. A raw quantity lacks a named estimator and uncertainty. Missing, negative or mismatched uncertainty blocks research export. Unexplained zero uncertainty raises a warning. The water example computes a deterministic input ratio, explicitly conditional on fixed N and V. Never report a zero standard error merely because a trajectory is unavailable.

Claim links use object identity. Two measurements with equal values can come from independent calculations. A single simulation cannot establish a temperature trend. Use multiple independent conditions, equilibration checks, uncertainty estimates that address time correlation and a justified comparison before drawing a conclusion. The current DOI pattern covers common bare DOIs and can reject uncommon valid suffixes. It never queries a registry.

## 8. Export a small, explicit record

Science fields are allowlisted. The plan does not serialize arbitrary plugin objects, credentials, the process environment or file paths. The study record links evidence by ID to the Markdown digest. This protects against mixing files by accident and keeps the prose out of JSON. Structured geometry can still be confidential. The full coordinate list keeps the example self-contained at the cost of file size. Large studies will need immutable file references and a separate manifest for engine-specific inputs.

## 9. Choose a narrow local execution path

A single explicit `LAMMPS` backend opts into local execution. Calling `prepare` only writes inputs. There is no submission path or automatic fallback that returns synthetic data. The core stays dependency-free. The optional external LAMMPS build supplies a tested integrator, thermostat and neighbor lists. The Linux reference used an isolated LAMMPS wheel and MPICH to provide its shared MPI library. Neither package is imported or required by Kidepolku. Other installations can supply their own executable.

`System.from_atoms(atoms, box)` wraps each atom as a separate one-site molecule and preserves `System.atoms()` and existing constructors. An omitted position starts at the origin for grid placement. An omitted charge is still unknown. The engine is restricted to neutral LJ sites and rejects explicitly nonzero charges. It requires a single symbol and a common positive molar mass. The cutoff must be strictly less than half the shortest cell side. This conservative policy avoids ambiguity in the periodic reference comparisons.

LAMMPS initializes Gaussian velocities with a required positive seed and removes center-of-mass motion. NVE requires an initial temperature, used only for velocity creation. NVT uses its target for both initialization and a Nose-Hoover thermostat. The damping time defaults to 100 timesteps and can be set using `Thermostat(coupling_time=...)`. It is recorded explicitly. Pressure control needs independent validation and NPT is rejected.

## 10. Convert at the engine boundary

`units real` directly accepts g/mol, fs and K and avoids a reduced-unit reference scale. The table covers the complete conversion contract.

| Property | LAMMPS real | Kidepolku | Direction |
| --- | --- | --- | --- |
| Molar mass, time, temperature | g/mol, fs, K | g/mol, fs, K | Convert compatible inputs with `.to` |
| Position, box, sigma, cutoff | angstrom | nm | Multiply by 10 on input and divide by 10 on output |
| Epsilon and cell energies | kcal/mol | kJ/mol | Divide by 4.184 on input and multiply by 4.184 on output |
| Pressure | atm | Pa | Multiply by 101325 |
| Velocity | angstrom/fs | nm/ps | Multiply by 100 |
| Force | kcal/(mol angstrom) | kJ/(mol nm) | Multiply by 41.84 |

Thermo normalization is explicitly disabled. The energy convention refers to one mole of replicas of this entire cell. Divide by the atom count for a per-atom molar value. Conversion to J for one cell uses 1000 divided by 6.02214076 × 10²³. Step numbers and atom IDs are integers. The log reader requires the unit style and normalization directives. Dump files lack a unit header, so standalone parsing requires `units="real"`.

## 11. Define the cutoff and estimator

The default pair calculation truncates the potential, setting both energy and force to zero for r at or beyond the cutoff. The example requests `shift=True` to subtract the untruncated energy at the cutoff from all interior pair energies. This removes an energy jump when pairs cross the cutoff. The force still has a discontinuity. Neither mode applies a long-range tail correction.

By default exclude steps through floor(0.20 × total steps), including step zero. Retain regular samples only, drop any partial final block, and estimate the mean and standard error from the same complete blocks. The default block has 100 samples at a stride of 10 steps. Require at least 5 blocks covering at least 50 samples. If insufficient, show a descriptive mean of remaining regular samples, or the final observation if none are regular. Warn and leave uncertainty unset. Identical block means also leave uncertainty unresolved.

For B complete blocks use the sample standard deviation of the B block means divided by √B. This estimator assumes stationarity and sufficiently independent block means. The minimum counts are guardrails. They do not establish adequate sampling. Inspect trends, repeat with multiple seeds and check sensitivity to burn-in and block size. Sampling error excludes model bias, finite-size effects, cutoff artifacts and integration error.

## 12. Allow one small text format beside Python

Python remains the complete interface. A `.study` file holds only `word: value` lines and an optional geometry, so a cluster user can change an engine without programming and Studio can hand a request to Linux. It has no variables, loops or expressions. `Study` in Python takes the same words. Anything beyond them belongs in a Python script. NVT selects each engine's verified thermostat and names it in the result.

## 13. Give every engine one request and one estimator

A `fluid` study becomes one `Fluid` value with plain numbers, positions and velocities. Each engine writes its own files, samples every ten steps and returns the same series. One function calculates means and errors for all of them. The older adapters stay as they were, because pinned evidence depends on them.

## 14. Use a Nose–Hoover chain for OpenMM fluids

Langevin friction of 10/ps slows diffusion. A dilute xenon gas then kept the even density of its starting grid, and its energy was 9% too high after 80 ps. Weaker friction removed the error. The chain leaves the motion almost free, gives `coupling` the same meaning as in LAMMPS and needs about six times fewer samples in a liquid. A centre-of-mass remover tells OpenMM that three modes are fixed. Without it the temperature would be 0.5% high for 216 atoms.

## 15. Judge an engine by many seeds and an independent program

An offset of 0.13 K was once reported for GROMACS from twelve seeds. It was chance. Claims about an engine now need independent seeds, a reference that shares no code with the engines, rules written before the run and a correction for many comparisons. See [the report](MVP_VALIDATION.md).

## 16. Treat a run folder as untrusted

OpenMM saves a Python function as a pickle inside XML. Reading it runs code. Kidepolku reads OpenMM files only through `read_openmm`, which accepts the object types it writes and nothing else. Hashes inside the same folder prove no origin.

## 17. Build installers from a list of files

Both installers take exact addresses and hashes. The Windows setup is unpacked by a short script instead of a package solver, so its content is a pure function of the list and the Kidepolku wheel.

## 18. Translate from one model, not from engine to engine

The text becomes a `Setup` that belongs to no engine. Each engine has one translator from it. A tenth engine then needs one translator and not nine. The old kinds of study keep their own adapters, because pinned evidence depends on them.

## 19. Verify every translation with energies from another program

Comparing two engines cannot show which one is wrong, and a single engine cannot show anything. A small double-precision program therefore computes the starting energy of every run by term. The check uses a finer Coulomb mesh than the run, so it tests the translation and not the mesh. It is cheap up to 100 000 atoms. For molecules the nuclear repulsion and the counts of functions and electrons play this role, because they can be worked out without an engine.

## 20. Refuse instead of replacing

An engine that lacks a method is refused by name and word. With `engine: all` it is left out and listed. Defaults that differ between engines, such as the thermostat, are printed in the ledger and in the result.

## 21. Write basis functions as numbers

One name can mean different functions in two programs. Kidepolku ships the published numbers and writes them into each input. The first test of this route found that PySCF read all elements of a file for one symbol. The count of functions caught it before any energy was accepted.

## 22. Put the constraints after the random forces in LAMMPS

LAMMPS applies fixes in the order in which they were made. With SHAKE made before a Langevin bath, rigid water settled at 304.0 K for a target of 300 K. In the other order it gave 300.4 K. Kidepolku makes the constraints again after each Langevin bath. A test keeps this order.

## 23. Keep the words English and explain them in Arabic

One set of words keeps studies readable for everyone and stable in archives. The Studio, the word list and the guide exist in both languages. Text from engines and checks stays in English, so it can be searched and quoted.

## 24. Prepare one good start for all engines

Molecules are placed on a grid, turned, and then pushed apart by their sizes alone. Every engine receives these positions. Most water models have hydrogen without a repulsive core, so a close contact can trap or crash a minimizer.

A survey of many seeds showed two problems that single runs had hidden. GROMACS crashed for 3 of 24 starts, because steepest descent lengthens its step without a limit and the exact solution for rigid water then fails. LAMMPS stopped far above the minimum, because its default restraint is so stiff that molecules cannot turn, and conjugate gradients need an energy that this restraint does not report. Both engines now hold the fixed distances with springs of 836 800 kJ/mol/nm² while they minimize, and LAMMPS uses FIRE. OpenMM keeps its own method. In the next survey all 164 runs passed, with 50 seeds on GROMACS and 16 on the others for each of two systems. LAMMPS also needs about a fifth of the time.

## 25. Ask the engines for their tools

The list of tools comes from each installed engine: its help, its classes or its input reference. A list written by hand would be wrong with the next release. A copy made in the same way is shipped for engines that are not installed, and it says so. Each entry states how it can be reached and whether Kidepolku checks it.

## 26. Pass native lines through and say that they are not checked

Wrapping every tool in a word of our own would take years and add errors. A native block gives access to all of them today. The price is that nothing checks these lines, so the check, the ledger and the results all say so, and the starting energy is verified without them. A native line may add to a study but may not contradict one of its words.

A study can come from someone else. LAMMPS can start programs, and OpenMM lines are Python. Only commands on a list are passed to LAMMPS, paths may not leave the run folder, and OpenMM lines are read as a syntax tree that allows creating forces and nothing else.

The last part changed in version 0.5.0.dev2, see decision 29.

## 27. Analyse every engine with the tools of one

GROMACS has the widest set of analyses. Kidepolku writes the last stage of every run as a GROMACS trajectory and prepares one run input from the same setup, so a tool gives comparable results for all engines. The conversion is tested against calculations with NumPy. The tools are not.

## 28. Give each further engine a folder of its own

AmberTools, Psi4, NWChem, CP2K, Quantum ESPRESSO and DFTB+ need libraries that conflict with each other or change the OpenMP library of the tested engines. Each gets its own environment below `more`, with fixed packages, and only its programs are linked into `bin`.

## 29. Measure native lines without understanding them

Two properties hold for every sound potential, whatever it means: its energy is of a sensible size, and its forces are the derivative of its energy. Both can be measured with six calculations of one structure, so this check covers thousands of styles at once. It warns and does not stop the run, because friction and random forces break the second rule for good reasons.

The first version compared two steps of opposite sign from the starting structure. It gave a false alarm for silicon on a perfect cubic lattice, where every force is zero by symmetry and nothing is left to compare. The atoms are now moved at random first. New interactions are also judged no harder than the plain cutoff of the checked model that they replace.

## 30. Send every molecule through one route

Proteins had their own routes with small fixed limits: 200 residues, 2400 atoms, 1000 steps. The limits did not come from an engine. The neutral model could already hold a protein, so a prepared protein is now a molecule like any other, with the same translators, the same check of the starting energy and the same results. The old routes stay as references and get no new features.

## 31. Separate the preparation from the simulation

A preparation ends with a complete structure and a record. The record lists what was kept, removed, added, predicted, chosen and assigned, why, and by whom. The study names the prepared file. So a protein that someone prepared with another program can be simulated too, and a study can be read without knowing how the structure was made. The record is the only thing that Studio, the command line and Python share about a preparation.

## 32. Say no with a way out

Missing loops, metals, ligands in a protein, nucleic acids and modified residues are not possible yet. A model without them would run and look right. Each is named with its place in the file. If it changes the molecule, the preparation stops. If it can be left out, a warning says which results must not be trusted.

## 33. Look at what a charge program did

AM1-BCC charges are calculated after a relaxation in vacuum. A zwitterion can lose its charges there. The program reports no error, and the charges look normal. The relaxed geometry is compared with the given one, and a moved proton stops the study. A single point without relaxation would avoid it, but its charges differ slightly from those that OpenFF was fitted with, so it needs a decision of its own.

## 34. Subtract what is known instead of allowing for it

LAMMPS, OpenMM and GROMACS count the pairs of equal atoms in the tail correction in three ways. The allowance covered the largest possible difference, which was 1440 kJ/mol for a protein with a single atom of one type. The check could not find a wrong parameter any more. The count of each engine is now calculated, and only rounding is allowed.

## 35. Check the end of a run as well

An independent reviewer planted mistakes in the translated files. The energy of the starting structure missed many of them: most torsions of a small molecule start at their minimum and have no energy, masses and fixed distances never have one, and the stages have input files of their own. A structure whose atoms are moved by up to 0.01 nm shows the torsions. The masses are read back from the files. After the run the independent program calculates the last frame, where everything has moved, with the input that really ran. In 90 short runs of water the difference stayed below 0.007 kJ/mol for each atom, which is the error of the mesh. Twice that is allowed. Ten times the allowance stops the study, less is a warning that no result hides.
