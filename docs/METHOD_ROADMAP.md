# A bounded path to Kidepolku v1.0

**Recommendation.** First make the LAMMPS preflight agree with the renderer. Then let a researcher reopen an existing trajectory, inspect units and atom identity, and defend a measured quantity before adding wider propagation options. This plan is research, not a feature announcement. See the [catalogue](METHOD_CATALOGUE.md), [tested matrix](METHOD_COVERAGE_MATRIX.md), [translation contract](METHOD_TRANSLATION_ARCHITECTURE.md) and [release gates](METHOD_TESTING_STRATEGY.md).

## Scope and evidence

The proposed v1 is a tested set of end-to-end slices, not 80 full integrations across 10 providers. Preserve the existing profiles at `418b111`, including offline source inspection and guarded neon experiments. Add these finite outcomes.

| Researcher outcome | Minimum v1 boundary | Explicit limit |
|---|---|---|
| Inspect and repair a failed setup | Coded LAMMPS preflight, one PDB site policy and one four-site bonded audit | No general topology conversion or automatic protonation |
| Compare a small fluid and continue a run | Current matched NVE plus GROMACS initial LJ forces, one same-build checkpoint continuation, one named Ar NVT and one isotropic NPT smoke case | No general NPT parity, no assertion of equilibrium |
| Analyse existing coordinates | One labelled DCD and topology, MDAnalysis with MDTraj checks, imaging, fit, RMSD, RMSF, Rg, contacts, assigned hydrogen bonds, RDF and conditional MSD | No promise to read every format or infer kinetics from wrapped coordinates |
| Test a ligand or bias | One RDKit graph, one OpenFF parameter path and an isolated OpenMM reference. Two small harmonic restraint controls | No docking, binding prediction, unrestricted chemistry or alchemical release claim |
| Defend and reproduce a number | A thermal time-series review, independent replica summaries and an offline artifact check across the three Ar engines | No automatic equilibration certificate, cluster submission or full article verdict |

### What justifies the ordering?

| Evidence reviewed on 20 December 2026 | What it establishes | Decision and limitation |
|---|---|---|
| [Systematic review of MD analysis tools](https://pmc.ncbi.nlm.nih.gov/articles/PMC8960308/) | Describes frequent RMSD use for proximity and the role of PCA. Warns about interpretation. | Prioritise mapping, alignment and RMSD before dimensionality reduction. No global user percentage follows. |
| [Review of SARS-CoV-2 Mpro studies](https://pmc.ncbi.nlm.nih.gov/articles/PMC9579205/) | Examples use RMSD, RMSF, hydrogen bonds, gyration and free-energy estimates. | Supports a coherent structure-analysis workflow. This is a narrow application literature. |
| [MoSDeF reproducibility study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12169611/) | Compared density workflows for five compounds using three MD engines and three MC engines. | Compare resolved inputs and observables. A working comparison does not imply popularity or full interchangeability. |
| [Shirts et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5581938/) and [Merz and Shirts](https://pmc.ncbi.nlm.nih.gov/articles/PMC6126824/) | Document implementation discrepancies and physical validation techniques. | Fund unit, force, cutoff and distribution checks before broad engine claims. |
| [Knapp et al.](https://doi.org/10.1021/acs.jctc.8b00391), abstract, and [Grossfield et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6286151/) | Replicate variability and correlated data can undermine conclusions. | Give window and replica evidence early slots. No universal replica count or discard fraction. |
| [CHARMM-GUI workflow](https://pmc.ncbi.nlm.nih.gov/articles/PMC4165794/), [advanced sampling workflows](https://pmc.ncbi.nlm.nih.gov/articles/PMC9601830/) | Show ion preparation, independently initialised replicas and multi-stage bias protocols in practice. | Preserve explicit preparation decisions. Complex sampling comes later because its validation depends on earlier work. |
| [Existing local priorities](research/RESEARCHER_PROBLEMS_AND_SOLUTIONS.md), [language design](research/LANGUAGE_USABILITY.md) and [15-person protocol](VALIDATION.md) | Identified risks and proposed tests, with no collected adoption outcomes. | Hold protected research time. Do not rank needs from assumed participant responses. |

I found no representative survey establishing a global ranking across these tools. Demand scores below are planning judgements informed by these workflows and by how often a dependency is needed inside the proposed profiles. They are not usage statistics. The first-hand evidence of [four mismatches](METHOD_TRANSLATION_ARCHITECTURE.md#first-observed-inconsistency) makes the first task unusually well bounded.

## Scoring and priorities

Each score spans 1–5. **D** expected demand, from narrow specialist to repeated prerequisite across profiles. **E** effort for the next useful increment, from a local check to several integrations. **R** scientific harm from an undetected error, from minor reporting friction to a changed physical conclusion. **P** value for cross-provider comparability, from one plugin to a common contract. A high P does not imply matching native algorithms. The proposed priority is **3D + R + P − E**. Risk increases the priority of testing a method. It never relaxes a gate.

Rank future v1 increments only. Break ties by the earlier proposed stage, then ID. Prerequisites can move execution ahead of value rank. Baseline scores capture maintenance value. Re-score after researcher observations, especially if a repeated need changes D by one point (three priority points). Do not treat tied scores as a measured ranking.

### Ten highest-priority increments

| Rank | Method | Score | Why it matters |
|---:|---|---:|---|
| 1 | M71 · Preflight agreement | 24 | A green check can still fail rendering in four reproducible cases. |
| 2 | M44 · Verified trajectory input | 23 | Every coordinate analysis depends on the frame clock, atom identity and scale. |
| 3 | M46 · Selection and fit | 23 | A different fit can completely change a structural comparison. |
| 4 | M25 · Stationarity review | 23 | A plausible mean can describe a transient or a trapped basin. |
| 5 | M22 · Energy minimisation | 23 | An iteration limit can otherwise be mistaken for a converged structure. |
| 6 | M38 · Energy and forces | 23 | Single-frame gradients expose scale and sign errors before chaotic divergence. |
| 7 | M73 · Evidence record | 23 | A conclusion must reference the actual calculation, not a copied value. |
| 8 | M74 · Reproducible artifact bundle | 23 | An independent reader needs to detect edited inputs and outputs. |
| 9 | M45 · Imaging and unwrapping | 22 | A box crossing can look like a displacement or a structural jump. |
| 10 | M47 · RMSD | 22 | A widely used structural question provides a small independent-reader demonstration. |

### All 80 method scores

Base means maintain the tested slice. Field means owner-run evidence is pending. Later is outside v1. A stage number covers only its listed increment. Multiple suffixed sessions form a dependency chain.

| Method | D | E | R | P | Score | Disposition |
|---|---:|---:|---:|---:|---:|---|
| M01 · Record identity | 5 | 3 | 4 | 4 | 20 | base |
| M02 · XYZ coordinates | 4 | 2 | 3 | 4 | 17 | base |
| M03 · Assembly and altloc | 5 | 3 | 5 | 4 | 21 | V08 |
| M04 · Protein repair | 5 | 3 | 5 | 4 | 21 | base |
| M05 · Hydrogen assignment | 5 | 3 | 5 | 4 | 21 | base |
| M06 · Box and packing | 4 | 2 | 3 | 4 | 17 | base |
| M07 · Periodic overlap check | 5 | 2 | 4 | 4 | 21 | base |
| M08 · Neon density start | 3 | 4 | 4 | 1 | 10 | base |
| M09 · Solvent box | 5 | 3 | 4 | 4 | 20 | base |
| M10 · Counterions and salt | 5 | 3 | 4 | 4 | 20 | base |
| M11 · Topology import | 5 | 4 | 5 | 5 | 21 | V09 |
| M12 · Protein force field | 5 | 4 | 5 | 4 | 20 | base |
| M13 · Bonded terms | 4 | 3 | 5 | 5 | 19 | V10 |
| M14 · Nonbonded exceptions | 4 | 3 | 5 | 5 | 19 | V11 |
| M15 · Rigid bonds | 5 | 3 | 4 | 5 | 21 | base |
| M16 · Shifted 12–6 LJ | 4 | 3 | 3 | 5 | 17 | base |
| M17 · Dispersion policy | 4 | 3 | 4 | 4 | 17 | V12 |
| M18 · Periodic electrostatics | 5 | 4 | 5 | 5 | 21 | base |
| M19 · FH2 argon | 3 | 4 | 4 | 1 | 10 | base |
| M20 · Neon M1 | 3 | 4 | 4 | 1 | 10 | base |
| M21 · Neon M3 | 3 | 5 | 5 | 1 | 10 | base |
| M22 · Energy minimisation | 5 | 2 | 5 | 5 | 23 | V13 |
| M23 · Initial velocities | 4 | 2 | 4 | 4 | 18 | base |
| M24 · Staged relaxation | 5 | 3 | 5 | 5 | 22 | base |
| M25 · Stationarity review | 5 | 2 | 5 | 5 | 23 | V05 |
| M26 · NVE propagation | 4 | 3 | 3 | 5 | 17 | base |
| M27 · NVT propagation | 5 | 3 | 4 | 5 | 21 | V14 |
| M28 · Isotropic NPT | 5 | 4 | 5 | 5 | 21 | V15 |
| M29 · Restart continuity | 5 | 3 | 5 | 5 | 22 | V16 |
| M30 · Independent replicas | 5 | 3 | 4 | 5 | 21 | V07 |
| M31 · Nosé–Hoover | 4 | 3 | 4 | 3 | 16 | base |
| M32 · Langevin middle | 4 | 3 | 5 | 3 | 17 | base |
| M33 · Stochastic rescaling | 4 | 3 | 4 | 3 | 16 | V14 |
| M34 · Volume controller | 4 | 3 | 4 | 3 | 16 | base |
| M35 · Cartesian restraints | 4 | 3 | 4 | 5 | 18 | V17 |
| M36 · Distance bias | 4 | 3 | 4 | 4 | 17 | V18 |
| M37 · Steered dynamics | 3 | 4 | 4 | 3 | 12 | later |
| M38 · Energy and forces | 5 | 2 | 5 | 5 | 23 | V19 |
| M39 · Thermal observables | 5 | 2 | 4 | 5 | 22 | base |
| M40 · Mass density | 4 | 2 | 4 | 4 | 18 | base |
| M41 · Pressure tensor | 4 | 4 | 5 | 2 | 15 | base |
| M42 · Windowed neon pressure | 3 | 4 | 5 | 1 | 11 | base |
| M43 · Block estimate | 5 | 2 | 5 | 5 | 23 | base |
| M44 · Verified trajectory input | 5 | 2 | 5 | 5 | 23 | V02 |
| M45 · Imaging and unwrapping | 5 | 3 | 5 | 5 | 22 | V03 |
| M46 · Selection and fit | 5 | 2 | 5 | 5 | 23 | V04 |
| M47 · RMSD | 5 | 2 | 4 | 5 | 22 | V06 |
| M48 · RMSF | 4 | 2 | 3 | 4 | 17 | V20 |
| M49 · Radius of gyration | 4 | 2 | 3 | 4 | 17 | V21 |
| M50 · Distance and contacts | 5 | 2 | 4 | 4 | 21 | V22 |
| M51 · Hydrogen bonds | 4 | 3 | 4 | 4 | 17 | V23 |
| M52 · Radial distribution | 4 | 3 | 4 | 5 | 18 | V24 |
| M53 · MSD and diffusion | 4 | 4 | 5 | 5 | 18 | V25 |
| M54 · Solvent exposure | 3 | 3 | 3 | 3 | 12 | later |
| M55 · Secondary structure | 3 | 3 | 3 | 3 | 12 | later |
| M56 · Green–Kubo shear | 3 | 5 | 5 | 2 | 11 | later |
| M57 · Alchemical windows | 4 | 5 | 5 | 5 | 17 | later |
| M58 · Thermodynamic integration | 3 | 4 | 5 | 4 | 14 | later |
| M59 · FEP and BAR | 4 | 4 | 5 | 4 | 17 | later |
| M60 · MBAR | 4 | 5 | 5 | 4 | 16 | later |
| M61 · Umbrellas and WHAM | 4 | 4 | 5 | 4 | 17 | later |
| M62 · Well-tempered metadynamics | 3 | 5 | 5 | 4 | 13 | later |
| M63 · Replica exchange | 3 | 5 | 5 | 3 | 12 | later |
| M64 · Ligand identity | 5 | 3 | 5 | 4 | 21 | V26 |
| M65 · Conformer generation | 4 | 3 | 3 | 2 | 14 | V27 |
| M66 · Partial charge assignment | 4 | 4 | 5 | 3 | 16 | V28 |
| M67 · Small-molecule parameters | 5 | 4 | 5 | 4 | 20 | V29 |
| M68 · Docking screen | 3 | 4 | 5 | 1 | 11 | later |
| M69 · Batch planning | 4 | 2 | 4 | 5 | 19 | base |
| M70 · MPI benchmark | 4 | 4 | 5 | 2 | 15 | field |
| M71 · Preflight agreement | 5 | 1 | 5 | 5 | 24 | V01 |
| M72 · Parameter history | 4 | 2 | 4 | 5 | 19 | base |
| M73 · Evidence record | 5 | 2 | 5 | 5 | 23 | V30 |
| M74 · Reproducible artifact bundle | 5 | 2 | 5 | 5 | 23 | V31 |
| M75 · Dihedral distributions | 4 | 3 | 3 | 4 | 16 | later |
| M76 · Principal components | 3 | 4 | 4 | 3 | 12 | later |
| M77 · Conformation clusters | 3 | 4 | 4 | 3 | 12 | later |
| M78 · Materials cell | 3 | 4 | 4 | 2 | 11 | later |
| M79 · Coarse-grained scales | 3 | 4 | 4 | 2 | 11 | later |
| M80 · Unit and observable checks | 5 | 2 | 5 | 5 | 23 | base |

## Protect people and calendar time

- **Before 18 January 2027.** Reserve two protected half-days per week for validation preparation and sessions, plus separate Hive preparation time. Freeze the [pilot script](validation/TASKS.md), build and [thresholds](validation/RESULTS_TEMPLATE.md) before recruitment. Obtain permission and consent separately. Use the existing 0.2.0 build for its historical pilot or a newly versioned study for the candidate. Never pool them. Run V01 and only as many small fixture tasks as fit the remaining time. No delivery deadline is inferred.
- **18 January–5 February 2027 inclusive.** Protect the entire requested Hive preparation window. Schedule zero feature sessions, release deadlines, participant sessions or cluster monitoring in this period. Record the last completed stage and next failing fixture before pausing. Do not use the interval as schedule slack.
- **From 6 February.** Resume the protected validation slots first. If a pilot gate fails, prioritise the most frequent blocker and any dangerous misconception. Freeze a new evaluation version for changes. Preserve independent walkthroughs and the separate [under-900-second task](research/LANGUAGE_USABILITY.md). Code completion does not close the human gate.
- **Independent field work.** A Roihu benchmark needs owner action, accounting and a compatible plugin. Apply the [20,000 core-hour screen](NEON_PRESSURE.md#roihu-benchmark). No job is scheduled by this roadmap. A passing timing screen is distinct from a scientifically completed study.

## One verifiable outcome per session

**41 proposed sessions** across 34 stage numbers, with the larger tasks split into a and b. The estimates are 70 focused engineering/review hours before unexpected blockers. They assume cached fixtures, a working provider, short tests and a narrow review per change. Allow about **50–55 sessions** with a 20–35% contingency. These are estimates, not guaranteed Plus capacity, calendar dates or measured throughput. Exclude recruitment, participant time, licensing delays, queues, full simulations and blocked-provider setup. A research or setup blocker ends with a documented failing fixture and a new estimate, never an inflated support label.

Read a dependency such as 02a as V02a. IDs in the second column refer to the catalogue. For every session inspect the previous commit, implement only the listed outcome, keep its fixture and rejection test, run the focused checks plus the release checks applicable to that change, update one status line and commit locally. A prepared native deck earns no dynamics claim. V33 and V34 gather existing reports, not a new suite of live experiments.

| Session | Methods | Depends on | Hours | Outcome and acceptance evidence |
|---|---|---|---:|---|
| V01 | M71 | baseline | 1 | **Complete.** LAMMPS preflight and rendering [reject all four cases before I/O](../tests/test_lammps_preflight.py). The [golden inputs](../tests/test_lammps_inputs.py) are unchanged. |
| V02a | M44 | 01 | 2 | A two-frame MDAnalysis import of a labelled topology and DCD. Reject missing atom correspondence. Return frame indices and input hashes. |
| V02b | M44 | 02a | 1 | Convert the same two frames to nm and ps against MDTraj. Require 10 Å = 1 nm and reject missing time origins. |
| V03 | M45 | 02b | 2 | One orthorhombic no-jump trajectory with boundary crossing, known images and refusal of ambiguous displacements. |
| V04 | M46 | 03 | 2 | Fit one rigid selection to a reference while preserving a separate measurement selection. Reject swapped IDs and degenerate maps. |
| V05a | M25 | 01 | 2 | An independent statistical inefficiency diagnostic on saved scalar data. Pass the fixed-seed AR(1) control. |
| V05b | M25 | 05a | 1 | An explicit window report. Reject injected drift, invariant and too-short inference. Preserve the existing descriptive estimator. |
| V06 | M47 | 04,05b | 2 | One protein backbone RMSD trace agrees with an independent reader on a rigid transform and a local perturbation. |
| V07 | M30 | 05b | 2 | A local replica manifest and equal-weight mean/SEM from three short independently seeded LJ traces. Refuse duplicates, gaps and mixed states. |
| V08 | M03 | 01 | 2 | One PDB alternate-site choice on a single asymmetric unit, with reversible mapping. Refuse unsupported assemblies. No new gap-building claim. |
| V09a | M11 | 08 | 2 | Read one explicit, rights-cleared bonded topology fixture. Preserve IDs, masses, charge and order. Reject a missing term. |
| V09b | M11 | 09a | 2 | Cross-read that one topology via a second provider, compare a frozen labelled graph and flag atom reordering. |
| V10 | M13 | 09b | 2 | A four-site term audit on the frozen fixture. Independently evaluate one bond, angle and proper torsion. Reject other functional forms. |
| V11 | M14 | 10 | 2 | One mixed four-site exclusion ledger. Recover the exact 1–4 LJ and electrostatic scales. Fail on a lost exception. |
| V12 | M17 | 11 | 1 | A two-site shift and tail policy check at the cutoff. Keep only the existing shift/no-tail execution profile. Refuse switches. |
| V13 | M22 | 01 | 1 | A stop report on the existing OpenMM minimisation, with separate capped and converged tiny controls and the correct norm. |
| V14a | M27, M33 | 12 | 2 | One GROMACS Ar NVT deck with explicit v-rescale and a single group. Compare processed settings and reject a silent algorithm substitution. |
| V14b | M27, M33 | 14a,05b | 2 | Real small GROMACS NVT integration and trace checks against an independently authored deck. Keep the claim at execution level. |
| V15a | M28 | 14b | 2 | One isotropic GROMACS Ar pressure-coupling proposal with explicit compressibility, coupling interval and algorithm. Verify processed MDP and reject invalid units. |
| V15b | M28 | 15a | 2 | Real short NPT Ar smoke test with changing cell. Independently reconstruct density. No equivalence to the protein MC barostat. |
| V16a | M29 | 14b | 2 | Controlled same-version GROMACS continuation on one frozen NVE case. Verify checkpoint and identity before resuming. |
| V16b | M29 | 16a | 1 | Continuous versus split NVE trace comparison with exact step accounting and documented precision budget. Reject duplicated seam records. |
| V17 | M35 | 10 | 2 | One periodic harmonic position restraint in OpenMM on a tiny system. Check quadratic energy, gradient, and a crossing. |
| V18 | M36 | 17 | 2 | One two-atom harmonic separation bias. Compare signed forces to an independent scalar derivative. Reject a zero spring. |
| V19 | M38 | 12 | 2 | One GROMACS LJ force extraction at step zero. Check atom IDs, sign and scale against analytical and existing engine results. |
| V20 | M48 | 06 | 1 | A fitted per-atom RMSF profile checked against a manually displaced fixture. |
| V21 | M49 | 04 | 1 | Mass-weighted radius of gyration for unequal masses with a missing-mass rejection. |
| V22 | M50 | 03 | 1 | One orthorhombic contact occupancy compared to explicit minimum-image pair counts and a second reader. |
| V23 | M51 | 22,09a | 2 | Hydrogen-bond event table using assigned D–H bonds. Confirm one included and two geometric exclusions at chosen thresholds. |
| V24 | M52 | 22 | 2 | One single-species RDF compared to independently counted periodic shells. Check self-exclusions and density normalization. |
| V25 | M53 | 03,07 | 2 | MSD and a conditional diffusion estimate on a known random walk with independent paths. Reject a ballistic-only fit. |
| V26 | M64 | 01 | 2 | A sanitised, atom-mapped RDKit SDF identity report for one public neutral molecule. Stop for unresolved stereochemistry. |
| V27 | M65 | 26 | 1 | A seeded ETKDGv3 conformer on that molecule, with preserved stereo and explicit embedding failure. |
| V28 | M66 | 27 | 2 | One reviewed charge protocol on one reference graph. Require a reproducible open backend and charge sum. Otherwise block this profile. |
| V29a | M67 | 28,11 | 2 | A pinned OpenFF assignment ledger on the same ligand with every term covered. Reject an untyped site. |
| V29b | M67 | 29a,19 | 2 | Compare one isolated ligand system in OpenMM to an independent pinned energy and force fixture. No protein–ligand binding claim. |
| V30 | M73 | 07 | 2 | Bind a registered estimate to its source trajectory and stage in the academic layer. Reject cross-run substitution and preserve the original export. |
| V31 | M74 | 30 | 2 | Recheck one common manifest across the three argon runs. A one-byte change must invalidate the affected record offline. |
| V32 | M69, M70, M71 | 31,16b | 1 | Publish the candidate capability manifest from existing test evidence, with untested MPI held as experimental. No submission. |
| V33 | all | all profiles | 2 | One release-candidate verification report from the required profile jobs and clean installs. Block absent evidence rather than filling gaps with skips. |
| V34 | all | 33,field reports | 1 | Assess the independent walkthroughs and frozen validation summaries. Publish a local release decision and explicit deferred claims. No automatic release. |

### Decisions deliberately deferred

- Keep the Kidepolku core open and usable offline. Prefer open tools and verified data rights. Test an [AmberTools](https://ambermd.org/AmberTools.php) file reader before any sander runner. Keep [pmemd](https://ambermd.org/GetAmber.php) and [NAMD](https://www.ks.uiuc.edu/Research/namd/license.html) separately licensed and conditional. No automatic transfer of the Amber14 OpenMM profile to them.
- Use [ASE](https://docs.ase-lib.org/ase/atoms.html) first for one cell and calculator reference, [HOOMD-blue](https://hoomd-blue.readthedocs.io/en/stable/units.html) first for one unit-mapped bead pair. Wait for observed need. Defer arbitrary crystals, reactive potentials, nonstandard membrane builders, polarisation and quantum electronic-structure workflows. They require new representations and references.
- Free energies, biased sampling, docking, Green–Kubo transport and full neon reproduction need dedicated sampling and validation budgets. A successful one-frame translation would misrepresent their evidentiary burden. Do not infer binding from a docking score or viscosity from NVT pressure data.
- Gaussian, Schrödinger and Desmond are later options only through a user-licensed external install and reviewed file terms. No bundling, mandatory account, proprietary defaults or licence bypass. [Earlier exchange review](research/INTEGRATION_ROADMAP.md). No current entitlement is assumed.
- Exclude arbitrary native scripting, lossless universal input round trips, implicit default translation, automatic submission and a new compiler. Store unsupported native material for inspection where rights allow. Reject unsupported combinations before running.

## Start here

**Single first stage · V01, M71.** It requires no new engine, external account, new model, data download or production run. It improves the trustworthiness of every later example.

> Work only on Kidepolku V01. Inspect Git and existing validation first. Reproduce the four cases in docs/METHOD_TRANSLATION_ARCHITECTURE.md on the eight-atom Ar control. Make explicit LAMMPS preflight and rendering share pure checks for seed range, NVE initial temperature, missing potential and the strict half-box cutoff. Return actionable findings before I/O, without recursion. Keep generic DryRun water planning and positive golden files unchanged. Add one positive control and regression cases proving no executable lookup, launch or output on rejection. Run focused tests, the full available suite, Ruff and strict mypy. Report skips honestly. Commit locally, do not push or submit jobs, and stop with a short Arabic report.
