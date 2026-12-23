# V33 · Local candidate verification

**Decision pending independent validation.** This report covers the development
snapshot `16fa6346c9fe062165196a633fe7c92035148f52` (V32, 0.3.0.dev0).
The [candidate manifest](../src/kidepolku/data/candidate.json) pins evidence
at V31. All 46 distinct test file digests matched the source used here.
All 80 catalogue IDs have dispositions, including 17 deferred IDs. Counting
IDs alone would misstate coverage. The 14 profiles below include one template
and one experimental route. No cluster or user validation took place.

## Recheck the snapshot

| Local artifact | SHA-256 of this build |
| --- | --- |
| candidate.json | `33338dc7e649f9324acde977dbecb1f1a51a65ab7698b3b45b49b47d858e7ae8` |
| kidepolku-0.3.0.dev0-py3-none-any.whl | `402be68f6d45d5211d88d65f0ae9957eb62cdbbf08c870335e9dae78e2aa759d` |
| kidepolku-0.3.0.dev0.tar.gz | `044baa4ded1d4ccdd445fbaaf2138dca731ec61e2bac92fb89893266eb4202a3` |

These are local build identifiers. Timestamps can change rebuilt archives.
Run `python -m build` from the checkout. Install the wheel into a separate
fresh environment per row, run `python -m pip check`, unpack the source
archive, then run `python -I -m pytest -q` there with each stem below expanded
to `tests/test_<stem>.py`. The interpreter must import the installed wheel.
All ten dependency checks passed. The core also imported offline with
no dependencies installed. No claim is made for other OS or build combinations.

CPython 3.12.14 on Linux x86-64, pytest 9.2.0, NumPy 2.5.5 for all scientific
Python jobs. The dash denotes no additional scientific Python provider.
Native binaries on PATH were LAMMPS 22 Jul 2025 Update 4 and mixed-precision
GROMACS 2025.2 (Debian). Use one thread with OMP_NUM_THREADS,
OPENMM_CPU_THREADS, OPENBLAS_NUM_THREADS and MKL_NUM_THREADS set to 1.
Set KIDEPOLKU_TEST_1UBQ=1 with the [reviewed cache](OPENMM.md) and
KIDEPOLKU_NEON_PLUGIN pointing at the [external verified folder](NEON_M3.md).
Missing prerequisites block the respective job.

| Job | Additional direct pins | Passed | Test stems |
| --- | --- | ---: | --- |
| remaining | — | 112 | `validation_summary`, `validation_exercises`, `neon`, `topology`, `neon_roihu`, `presets`, `protein`, `cli` |
| core | — | 179 | `backends`, `units`, `observables`, `simulation`, `academic`, `lj`, `system`, `bio_records`, `bio_cache`, `lammps_preflight`, `candidate` |
| lmp | — | 141 | `lammps_inputs`, `lammps_run`, `lammps_parse`, `lammps_analysis`, `neon_lammps`, `neon_m3`, `neon_pressure`, `neon_stress`, `cutoff`, `fh_lammps`, `feynman_hibbs` |
| gmx | MDAnalysis 2.11.0 | 42 | `gromacs`, `gmx_bath`, `checkpoint`, `distance` |
| analysis | MDAnalysis 2.11.0, mdtraj 1.11.2 | 148 | `trajectory`, `trajectory_units`, `no_jump`, `alignment`, `rmsd`, `profiles`, `rdf`, `periodic`, `hbonds`, `diffusion`, `topology_graph`, `altloc`, `language_guides` |
| stats | scipy 1.18.1, pymbar 4.0.3 | 28 | `diagnostics`, `replicas` |
| openmm | openmm 8.6.1, pdbfixer 1.12.0 | 68 | `minimum`, `position_spring`, `openmm`, `openmm_lj`, `bonded_audit`, `pair_ledger`, `protein_preparation` |
| rdkit | rdkit 2025.9.6 | 12 | `ligand_graph` |
| three | openmm 8.6.1, MDAnalysis 2.11.0 | 8 | `initial_forces`, `manifest`, `shared_state` |
| openff | [openff] and CPU torch (see pins below) | 15 | `assignment`, `ligand_graph` |

For the final row install CPU torch 2.9.1+cpu first and request the wheel's
`openff` extra. Its direct pins are RDKit 2025.9.6, OpenMM 8.6.1, OpenFF
Toolkit 0.19.1, Interchange 0.5.5.post1, Units 0.5.0 and Force Fields
2026.11.0.post1. These jobs are complementary to the combined developer
environment, which used a reduced OpenFF installation for these paths.

**741 distinct tests passed, zero skipped.** The 12 ligand graph tests ran
twice across the isolated jobs. Do not count them twice. The full V32 suite
also passed in one environment with 74 upstream DCD deprecation warnings.
The reader is pinned. Ruff, format, strict mypy and both builds passed.
The core job ran water planning and dry argon. The three-engine job ran
`examples/compare_engines.py`. The language-guide tests exercise both guides.
All 28 additional V09b–V32 prompt blocks were identical across languages
and executed in order on the installed wheel with providers, the documented
fixtures, 1UBQ run, 32 synthetic walks and generated engine runs supplied.
The short-run diagnostics withheld uncertainties.

## Limits of each claim

The counts below refer to tests in each profile's pinned files, including
negative cases. They overlap. Read `capability(name).evidence` for exact
paths and hashes. The linked controls, their native outputs generated on
demand and the [coverage key](METHOD_COVERAGE_MATRIX.md) define the scope.

| Profile | Status | Tests | Evidence and boundary |
| --- | --- | ---: | --- |
| batch | dry-run | 13 | Water template only. Wall-time checks and print-only body. No scheduler result. |
| mpi | experimental | 5 | Stub launcher exit 42 stops after the probe. No real ranks, timing or accounting. |
| preflight | local-test | 9 | Four LAMMPS rejections before I/O, including a half-box cutoff. Positive golden control. |
| structure | local-test | 152 | Single asymmetric unit and explicit [linear4](../tests/fixtures/topology/linear4.json) graph. PSF IDs 31, 7, 92, 14 in order. Separate OpenMM term controls give 1.5, 0.72256402 and 1.88149010 kJ/mol. Missing or repeated terms fail. |
| argon | local-test | 13 | Three engines on the same initial conditions below. Two-site force checks at 0.35 and 0.40 nm, largest GROMACS error 0.0000966 kJ/mol/nm against 0.0002. Reordered sites fail. |
| bath | local-test | 25 | [GROMACS](GROMACS.md) 21 records for each bath. NVT reference temperature discrepancy under 1e-4 K. Largest NPT density difference 0.000159 kg/m³ against 0.001. Split and continuous NVE match over 41 records. Duplicate seams fail. |
| protein | local-test | 41 | Single cached [1UBQ transient](ENGINE_VERIFICATION.md), CPU. No claim about repairing real gaps. A constrained minimizer hitting its cap cannot certify convergence. |
| argon-fh2 | local-test | 62 | [85 K pair checks](FEYNMAN_HIBBS.md) include a residual force of 0.00000275 kJ/mol/nm at the analytic minimum. Other orders rejected. |
| units | local-test | 16 | Registered dimensions, decimal conversions and shape errors. No trajectory propagation involved. |
| neon | local-test | 57 | [30.26 K stress](NEON_STRESS.md) checks include an M3 minus M1 closure residual of 4.19e-18 MPa. Guard at 1.21 Å. No article verdict. |
| restraints | local-test | 10 | Static periodic spring and two-site pull. Force residuals 4.31e-10 and 5.43e-7 kJ/mol/nm against 1e-7 and 1e-5 respectively. No biased sampling. |
| trajectory | local-test | 88 | Trusted DCD mapping only. Five-frame contact fractions 0.4, 0, 0.6. Three RDF shells each count one pair. Random walks below. Ballistic motion fails. |
| ligand | local-test | 15 | [Mapped S-butanol](LIGAND_CONTROL.md), 15 sites, 14 bonds, 25 angles, 30 proper paths. Unassigned sites fail. Isolated single point only. |
| evidence | local-test | 57 | Across 1,000 seeds per process the two-SEM drift screen flagged 4.6% Gaussian and 4.9% AR(1) controls. Duplicate replicas and substituted evidence fail. An edited byte invalidates the affected Ar run offline. |

### Numerical re-read

For 216 neutral Ar sites, 1 fs, 100 NVE steps and 101 rows including the
initial state, the maximum absolute differences from the LAMMPS log in a
local comparison were as follows. No means or statistical independence
assumption enter this comparison.

| Reader | Potential (kJ/mol) | Kinetic (kJ/mol) | Temperature (K) | Pressure (Pa) |
| --- | ---: | ---: | ---: | ---: |
| OpenMM | 2.03e-9 | 1.50e-8 | 0.00010442 | 8.65 |
| GROMACS | 0.00071625 | 0.00027908 | 0.00018652 | 353.62 |
| [Absolute limits](../tests/test_shared_state.py) | 0.02 | 0.02 | 0.02 | 20000 |

The [walk control](../tests/test_diffusion.py) used 32 independent seeds,
512 frames each and lags 1–16 ps. D was 0.00517131 ± 0.00012706 nm²/ps
(between-path SEM). The 95% Student interval [0.00491218, 0.00543044]
includes the imposed 0.005. The log slope was 1.01194. The [isolated ligand
control](../tests/test_assignment.py) gave 71.54309909 kJ/mol with absolute
error 2.84e-14 against 1e-6. Across 45 force components the largest error
was 9.59e-7 kJ/mol/nm against 1e-4. Neither control establishes predictive
accuracy for a new molecule.

## Outstanding evidence

The [release criteria](METHOD_TESTING_STRATEGY.md) still require independent
walkthroughs and frozen field reports. There are zero independent trials.
No actual MPI scaling, authenticated FirecREST session or commercial engine
was tested. W01 passed 26 offline checks including browser mocks. Managed
Chromium blocked the unpacked extension load. This candidate stays local-test
only. A code test cannot resolve the field gates.

The README describes bounded development workflows. The live homepage
matched the separate gh-pages revision `7583b10978dc67f63978f620607589947917072e`
byte for byte at inspection. It identifies 559 tests as the older V01–V07
snapshot and omits later workflows. Do not interpret that count as the
candidate total. No site changes, store submission or release were made.
