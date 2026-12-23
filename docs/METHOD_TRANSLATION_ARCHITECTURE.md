# Translating a scientific request into an inspectable calculation

**Decision proposed against `418b111`.** Keep the [embedded Python language](research/LANGUAGE_USABILITY.md). Describe each observable or physical operation once, in scientific units. Delegate numerical work to an installed provider. Treat a translation as a specific claim about a method, a model, a version and a result. The [catalogue](METHOD_CATALOGUE.md) defines those claims. The [matrix](METHOD_COVERAGE_MATRIX.md) limits what can be advertised today.

## Current seams to preserve

| Existing behaviour | Evidence | Consequence for migration |
|---|---|---|
| Local and Slurm planning return a DryRun. The water script tests geometry and writes a print-only template. | [Backends](../src/kidepolku/backends.py), [water example](../examples/water_check.py) | Preserve setup without an interaction model. Never interpret a planning backend as an engine. |
| Simulation dispatches explicitly. LAMMPS.prepare returns a plan. GROMACS.prepare writes GRO, TOP and MDP and returns a directory. | [Simulation](../src/kidepolku/simulation.py), [LAMMPS](../src/kidepolku/lammps/runner.py), [GROMACS](../src/kidepolku/gromacs.py) | Wrap these entry points before attempting dispatch changes. No new dependency for core installation. |
| Shared classical initial state is already normalised. The finish step reuses LAMMPS thermo and statistics code. | [Portable state](../src/kidepolku/_portable.py), [shared tests](../tests/test_shared_state.py) | Extract provider-independent time series only under equivalence tests. A nonempty trajectory or valid header cannot establish all coordinates. |
| OpenMM Reference argon creates a custom force and integrator. A separate CPU ProteinSimulation path reviews 1UBQ, prepares and minimises it and runs NVT then NPT. XML is created during execution. | [Argon](../src/kidepolku/_openmm_lj.py), [protein](../src/kidepolku/openmm_backend.py), [preparation](../src/kidepolku/_prepare_protein.py) | Keep separate capability profiles. Offline OpenMM XML preparation is a proposal. Protein NPT gives no permission to run arbitrary NPT LJ. |
| Planning and LAMMPS provenance, shared engine records and academic exports have different boundaries. | [Provenance](../src/kidepolku/provenance.py), [engine records](../src/kidepolku/_engine.py), [Experiment](../src/kidepolku/experiment.py) | Read old schema versions. Add a common view with explicit absent fields. Current Experiment export accepts DryRun or LAMMPSRun only. |

This extends the [current architecture](ARCHITECTURE.md) and [decisions](DECISIONS.md). The earlier [integration roadmap](research/INTEGRATION_ROADMAP.md) remains useful for terms and dependencies. Its engine timetable is historical.

### First observed inconsistency

An in-memory inspection at the baseline used eight neutral Ar sites, 39.948 g/mol, a 2.2 nm cubic 2×2×2 grid, the argon preset, NVT at 85 K, 1 fs, seed 42 and 100 requested steps. The control passed both checks. Changing one field at a time produced the following results. No executable was invoked.

| Change | `check(LAMMPS()).ok` | [Input renderer](../src/kidepolku/lammps/inputs.py) | Proposed code |
|---|---|---|---|
| seed 0 | True | Needs seed 1…900000000 | lammps.seed |
| NVE() without initial T | True | Needs velocity initialisation | lammps.initial_temperature |
| potential None | True | Needs a supported potential | lammps.potential |
| cutoff 1.1 nm | True | Must be strictly below half the shortest side | lammps.cutoff |

[V01](../tests/test_lammps_preflight.py) resolved these four cases by sharing checks before any directory is created. The table records the historical failures. An explicit backend check can validate scientific compatibility without asserting that the executable is installed. Preserve generic geometry checks.

## Proposed contract

Use ordinary typed records. Introduce the smallest common fields when two providers or a reader actually share them. No compiler, universal native command dictionary or remote execution service is required.

| Step | Input → output | Owner and hard stop |
|---|---|---|
| Define | Research question + ordered stages → StudySpec | Core records method ID, model revision, parameters, ensemble algorithm, state, sample cadence and evidence goal. Missing units or ambiguous names fail here. |
| Resolve | StudySpec + cited presets → ResolvedStudy | Core freezes effective inputs, typed quantities, atom IDs, per-stage seed, initial cell and dependency hashes. A reference structure is distinct from a prepared topology. |
| Check | ResolvedStudy + declared provider profile → Report | Pure core and adapter rules produce severity, stable code, field path, observed value, allowed set, alternative and source. Accumulate independent findings. Block unsupported combinations even when each part exists. |
| Inspect environment | Requested target → RuntimeFingerprint | Optional explicit probe identifies engine and package version, build options, linked plugins, precision, platform and rank layout. Missing runtime can leave an offline plan inspectable, with execution blocked. A required plugin mismatch stops before dynamics. |
| Prepare | ResolvedStudy + accepted profile → NativePlan | Adapter writes a fresh directory, unit ledger, native inputs, expected outputs, argument vector and manifest. Separate offline rendering from native preprocessing and record both. No scheduler submission. |
| Execute | Rechecked NativePlan + explicit run request → Attempt | Rehash inputs and validate runtime against the accepted profile. Launch with a literal argument vector and controlled environment. Preserve stdout, stderr, exit, rank count and partial files after failure. No implicit retries with new physics. |
| Read | Attempt or explicitly imported files → Series and FrameStream | Adapter decodes versioned schema. Check rows, step grid, unit system, cell, site map, finite fields and final step. Interrupted output is diagnostic only. Stream large trajectories. |
| Verify | Series + source contracts → VerificationReport | Core verifies closure, units and invariants before estimation. Store independent references and tolerances. Failure retains raw evidence with no scientific pass. |
| Infer | Eligible window + estimator specification → Estimate | Statistics layer owns burn-in, autocorrelation, sample count, tail, interval and failure reason. Distinguish frame values, trajectory means and across-replica estimates. |
| Cite | Verified estimates + manifest → StudyRecord | Academic layer checks run identity, evidence links and source licences. A passed calculation does not certify the claim. |

**Capability key.** Match method revision × system class × boundary geometry × interaction form × algorithm × observables × provider build. A declared profile also lists input and output formats, valid parameter domains, decomposition support, optional dependencies, reviewed versions and test IDs. Separate unavailable, explicitly unsupported, unverified build and missing input. Never fall back to another thermostat, precision, potential or charge model. Keep a user-facing explanation of an allowed alternative.

| Example request | Decision under this design | Current evidence |
|---|---|---|
| Shared-velocity NVE argon, shifted LJ, no tails | Three narrow profiles, same initial state. Reject a bath or missing seed in portable profiles. | [Shared state tests](../tests/test_shared_state.py) |
| Generic LJ NPT on LAMMPS | Reject before files or process. A native command alone is insufficient. | [Input tests](../tests/test_lammps_inputs.py) |
| Neon M3 stress on LAMMPS | Only at 30.26 K with pinned M1 table, external binary and parameter hashes, both styles, valid cell and 1.21 Å guard. Require the rank-specific probe for MPI. | [Plugin](NEON_M3.md), [sector tests](../tests/test_neon_stress.py), [MPI plan](NEON_PRESSURE.md#roihu-benchmark) |
| Same model on GROMACS or OpenMM | Reject before launch. The LJ FH2 model cannot replace the Hellmann table or Ne₃. | [M1 tests](../tests/test_neon_lammps.py), [M3 tests](../tests/test_neon_m3.py) |
| RMSD of an uploaded DCD | V02–V06 require a labelled topology, trusted order sidecar, valid time origin, selection and explicit alignment policy. No engine run required. | [MDAnalysis](https://docs.mdanalysis.org/stable/documentation_pages/analysis/rms.html), [MDTraj](https://mdtraj.readthedocs.io/en/latest/api/generated/mdtraj.rmsd.html) |

## What survives translation

**Scientific identity.** Preserve source identifier, URL or DOI, revision, licence and content hash. Each derived structure has a separate byte identity and an original-to-prepared map with explicit added, removed and modelled atoms. Persist coordinate order, residue/chain IDs, charge state, variants, water, ions and constraints. An unreviewed download cannot proceed directly to force assignment. For chemistry, [OpenFF molecule order](https://docs.openforcefield.org/projects/toolkit/en/stable/users/molecule_cookbook.html) must be matched by map, not file position.

**Parameter history.** Follow [preset tests](../tests/test_presets.py). Store immutable defaults, their citations, units, effective values and changed fields. A manual number identical to a preset does not acquire its citation. Changing σ alone keeps the [absolute cutoff](PRESETS.md) fixed. In a future schema distinguish an explicitly repeated default from an effective change. Keep source defaults separate from example settings, engine-generated choices and derived numbers. E.g. an argon cutoff derived once as 2.5 × 0.3405 nm is 0.85125 nm. Changing σ to 0.36 nm gives no right to change that length to 0.90 nm.

**Unit ledger.** Every transformation stores source unit, destination unit, extensive basis, sign, conversion and rounding precision. Preserve original bytes. Use [Kidepolku dimensions](../src/kidepolku/units.py), [LAMMPS real conversions](../src/kidepolku/lammps/real.py), [GROMACS conventions](GROMACS.md) and [OpenMM definitions](OPENMM.md).

| Example crossing | Required interpretation |
|---|---|
| Å, fs, Å/fs → nm, ps, nm/ps | Multiply by 0.1, 0.001 and 100 respectively. Scaled fractional coordinates require a cell transform first. |
| kcal/(mol Å) → kJ/(mol nm) | Multiply by 41.84. A molar cell energy in kJ/mol becomes J per cell by multiplying by 1000 and dividing by Avogadro's constant. |
| atm and bar → Pa | 101325 and 100000 respectively. [LAMMPS atomic stress](https://docs.lammps.org/compute_stress_atom.html) is negative pressure × volume. Sum, negate and divide by the cell volume. |
| Amber positional restraint to a half-prefactor convention | For [sander](https://ambermd.org/doc12/Amber26.pdf) §23.6, kΔx² in kcal/mol with Å becomes ½KΔx² with nm and kJ/mol via K=836.8k. Units alone miss the factor two. |
| Absolute trajectory step and relative observation step | [Protein simulation](OPENMM.md) DCD uses absolute steps. CSV starts its clock at NPT. Preserve the integer origin, dt and stride, then compute physical time. |

**Artifacts.** Keep LAMMPS input, data, tables, log, dump and extra series. Keep GROMACS GRO, TOP, MDP, processed settings, TPR, process logs and analysed series. For OpenMM keep the reviewed structure, exact XML, serialized state and integrator, DCD, CSV and preparation report. Preserve native checkpoints separately from portable snapshots because [OpenMM checkpoints](https://docs.openmm.org/latest/api-python/generated/openmm.app.simulation.Simulation.html) depend on hardware and build. A changed input starts a new revision. Hash paths relative to a run root. Exclude credentials, environment dumps, personal paths, private structures and externally licensed binaries from shareable bundles. Follow [NOTICE](../NOTICE). Structure the graph as entities, activities and responsible software following [PROV-DM](https://www.w3.org/TR/prov-dm/), without requiring an RDF runtime.

**Version drift.** Pin the test profile and parser schema together. Include executable or package fingerprint, platform, precision, threads, rank count and data versions. For an unknown build allow an unverified plan, block verified execution until a compatibility fixture passes, and never label a new build verified solely because its version string matches. Archive a failing output fixture with rights to redistribute it. Run the old and new fixtures side by side before extending support. Permit a matching reader on archived files without requiring the original engine executable.

## Adding one method, illustrated by M47

1. Freeze a question and a negative example. A rigid rotation and translation should give zero fitted RMSD within numerical tolerance. A swapped atom map must fail.
2. Declare the input identity, units, reference, image policy, fit/report selections and weights in the shared definition. Return time in ps and length in nm. State the exact formula in the test specification.
3. Select a provider only after verifying its capabilities. MDAnalysis and MDTraj use different units and fitting defaults. Pass explicit settings, keep originals unchanged and record the transform.
4. Save the reader invocation, atom map and frame selection as the inspectable native recipe. Map errors back to the responsible field. An analysis adapter need not synthesize an MD input deck.
5. Test the analytic fixture, rejection, a matched independent reader, one small real trajectory and a researcher task under the [testing policy](METHOD_TESTING_STRATEGY.md). Reserve cluster evidence for a claim that actually requires it.
6. Only then change the exact matrix cell, with test ID, verified versions, licenses, uncertainty rules and a working example. Leave all wider combinations unadvertised.
