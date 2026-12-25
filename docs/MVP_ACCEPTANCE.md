# Acceptance criteria for the first usable version

These criteria were written because none existed. Each one has a check that
can fail. The [validation report](MVP_VALIDATION.md) gives the evidence.

| # | Criterion | Check |
| --- | --- | --- |
| 1 | One study file reaches fluids, molecules, spectra, solutions and proteins | `tests/test_study.py` with real engines |
| 2 | The same fluid words run on LAMMPS, OpenMM and GROMACS in NVE, NVT and NPT | `tests/test_fluid.py` |
| 3 | Two atoms give the exact energy, pressure and temperature on each engine | `test_one_pair_is_exact` |
| 4 | Temperature equals the target within the error of at least 64 seeds | Validation report |
| 5 | Energy, pressure and density agree with an independent Monte Carlo program in four states | `developer/validation/validate.py`, Holm level 0.01 |
| 6 | Quantum engines reproduce published energies | `developer/validation/exact.py quantum` |
| 7 | Studio reviews, runs, stops, compares and reopens a fluid | `tests/studio_fluids.cjs` in a real browser |
| 8 | The shared route is not slower than the older one and writes less to disk | `developer/benchmarks/fluid_speed.py` |
| 9 | Wrong words, broken engines and unstable runs give a clear message and exit code | `tests/test_study.py`, `tests/test_fluid.py` |
| 10 | The whole test suite passes with real engines. Every skip is explained | `python -m pytest` |
| 11 | No high security finding is open | `tests/test_shared_files.py` and the review in the report |
| 12 | The Linux installer works in an empty folder and an empty shell | `install/linux.sh`, then `doctor --test` |
| 13 | The Windows setup is byte-identical when built twice | `developer/windows/build.py` |
| 14 | Earlier evidence hashes and public Python calls are unchanged | `tests/test_candidate.py` and the original tests |

## Not part of this version

Mixtures, charged fluids, GPUs, MPI launch, restart of a fluid, production
runs of proteins, and any claim about user success. The hold on
[v1.0](RELEASE_DECISION.md) stays until independent researchers have tried it.
