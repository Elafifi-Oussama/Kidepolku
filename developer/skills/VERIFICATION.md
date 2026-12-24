# Local verification · 24 December 2026

**Outcome.** Codex discovered all 14 skills from the project. Application tests passed before and after the skill installation. The v1.0 decision remains HOLD. These are development checks, with no independent researcher, release or cluster evidence.

## What was measured

Baseline `f731b11ac23c780c8b58aca5e6105c9ef6ad31a0` on Linux x86-64, CPython 3.12.14. Both full runs used separate temporary exports of the Git index, the second with the reviewed skills present. Development reports, lock checks and local line-ending rules were finalized separately. No source, test, example, dependency, packaging, agent profile or release file from the baseline was edited. All application tests ran against the same application bytes.

| Check | Observed | Scope |
| --- | --- | --- |
| Full suite before | 1,638 passed, 125 warnings, 338.87 s | Zero failures or skips |
| Full suite after installation | 1,638 passed, 125 warnings, 388.14 s | Zero failures or skips |
| Focused MD, deck, units, statistics and release review | 118 passed | Eleven existing test modules |
| Trajectory procedures | 58 passed, 47 warnings | Units, no-jump, alignment and RMSD |
| Developer controls | 6 passed | Inventory, mutation, policy after rehash, extra file, symlink, floating pin |
| Extension and Studio | 25 Node tests passed and Studio modes passed in Chromium | Separate local checks. No authenticated browser or live HPC services |
| Ruff and strict mypy | Lint and format passed. 287 configured Python sources plus two developer files passed | No type or rule relaxations |
| Build and installation | Wheel and sdist built. Fresh offline install with no dependencies passed `pip check`, import and unit construction | 193 wheel package entries matched the checkout byte for byte. Neither archive contained agent, skill or developer files |
| Installed wheel, scientific environment | 92 passed, 47 warnings | Unit, LJ, LAMMPS input and trajectory subset with existing test providers available separately |

The focused, installed and full counts overlap. They must not be added. The full-suite warnings came from the pinned MDAnalysis 2.11.0 DCD reader announcing future timestep behavior. Recheck frame copies and the independent MDTraj 1.11.2 controls before changing that pin. The suite includes real local CPU engine tests as well as mocks. Runs overlapped other checks and used separate temporary locations. Their elapsed times are not performance comparisons.

## Discovery and trust

- The initial local `skills/list` returned zero entries under this project's `.agents/skills`. After installation, Codex CLI `0.172.0-alpha.2` returned 14 enabled entries with `scope=repo` and zero listing errors. A temporary home, stdio app server, `initialize`, `initialized` and `skills/list` with the repository as cwd and `forceReload=true` were used. No agent turn or credentials were supplied. The CLI warned that temporary path aliases could not be created and project configuration, hooks and execution policies were disabled in the temporary untrusted profile. Skill discovery still succeeded.
- The lock checks all 32 installed files. The explicit-only setting was checked in each policy file. No model-routing guarantee was inferred from the registry response. Five project or adapted review procedures plus the trajectory procedure were read as local checklists for this review. No upstream helper was executed. The separate `check-skills` procedure was not used to approve itself.
- Before integrating, the four upstream instruction files and four corresponding licence files matched the Git blob IDs in the pinned GitHub trees. Local SHA-256 digests of the source instructions, adaptations, licences and policies are in [the lock](skills.lock.json). This verifies byte identity against the selected revisions, not publisher identity or future safety.
- No changes were made to global skill paths, the project's ten agent profiles or the V31 candidate manifest. All 46 evidence digests matched. `python docs/validation/summarize.py docs/validation/SESSION_DATA.csv` returned “No closed sessions. Decision pending.”

The scoped change scan found 41 non-executable text files and resolved 115 local Markdown references. Checks covered unexpected paths, large files, symlinks, common credential patterns, personal home paths, email addresses and project IDs. There were no matches requiring removal. This is a limited static screen, not proof that every future skill or remote resource is safe.

## Applying the procedures

### LAMMPS review

[The checked fixture](../../tests/fixtures/lammps/in.lammps) lines 2–5 set real units, atomic sites and periodic boundaries before the single data read. [The data](../../tests/fixtures/lammps/system.data) have two atoms of one type, 39.948 g/mol, in a 30 Å cube. Lines 6–10 use ε = 0.2380497131931166 kcal/mol, σ = 3.405 Å and cutoff 8.5125 Å = 2.5σ, shifted without a tail correction, with a 2 fs timestep. Lines 11–18 have seed 42, one NVT integrator at 85 K with 200 fs damping, unnormalized energy totals, pressure in atm and ID-sorted coordinates, velocities and forces. The static two-step deck and planted preflight failures verify an input contract only. They are not measurements of equilibrium.

### OpenMM phase review

The [recorded startup chain test](../../tests/test_complex_stability.py) checks the source and final-state hashes before reading the continuation. [The recorded model](../../docs/COMPLEX_MD.md) uses ff14SB, TIP3P, Sage 2.2.1, a 1 fs step and reviewed ligand charges. These data refer to one saved example, separate from the pocket replica set.

| Stage | Saved evidence | Consequence |
| --- | --- | --- |
| Startup | No pressure metric | Do not fill missing pressure |
| NVT | 21 frames spanning 0–0.5 ps | No pressure target |
| NPT | 100 frames spanning 0.525–3 ps, pressure mean −420.176472 bar against 1 bar target | Drift flagged, SEM withheld. No equilibrium claim |

No new trajectory was generated for this interpretation. Extend sampling and independently validate the model before interpreting equilibrium properties.

### Numerical review

Using [the existing generator](../../tests/test_diagnostics.py), 100,000 samples per control and 50 fs intervals, the pre-existing tolerances were 0.1 absolute for independent g and 20% relative for AR(1). The latter has large-sample `g = (1 + 0.8)/(1 − 0.8) = 9`. The corrected SEM uses `sqrt(g)` times the naive SEM.

| Pressure control | Estimated g | Effective samples | Naive SEM, MPa | Corrected SEM, MPa |
| --- | ---: | ---: | ---: | ---: |
| Independent Gaussian, seed 2027 | 1.023167 | 97,735.75 | 0.00315335 | 0.00318967 |
| AR(1), seed 0 | 8.901291 | 11,234.33 | 0.00316434 | 0.00944081 |

Both controls passed. These are synthetic data. Agreement with the two prescribed values does not establish stationarity of a new series.

### Trajectory review

[The M47 fixture](../../tests/test_rmsd.py) has 12 ordered sites, frames 0–4 at 0.01 ps spacing, a trusted DCD sidecar and zero image counters. Use continuous coordinates, reference 0, uniform weights and either no fit or a proper Kabsch fit. The raw reference in nm is `sqrt(sum / 12) / 10` for squared sums `0, 0, 818, 25, 488` in Å². The maximum raw analytic difference was 1.11 × 10⁻¹⁶ nm.

| Frame | Raw RMSD, nm | Fitted RMSD, nm |
| ---: | ---: | ---: |
| 0 | 0 | 0 |
| 1 | 0 | 0 |
| 2 | 0.82563107 | 3.29 × 10⁻¹⁶ |
| 3 | 0.14433757 | 0.12955990 |
| 4 | 0.63770422 | 0.05099201 |

Independent MDTraj coordinates and MDAnalysis RMSD gave a maximum absolute difference at frame 2 of 3.04 × 10⁻⁸ nm raw and 3.65 × 10⁻⁸ nm fitted, both below the existing 10⁻⁶ nm bound. The mirror stayed distinct. Both series warned that five samples were too short for g. Neither returned an uncertainty.

## Recheck locally

Use a reviewed checkout and the existing [provider setup](../../docs/CANDIDATE_VERIFICATION.md) plus optional newer engine and test fixtures used in this environment. No private paths are required by the skills. For the parallel command pytest 9.2.0 and pytest-xdist 3.9.0 were present. Without the latter run `python -m pytest -q` and report all skips. Set OpenMP, BLAS and OpenMM worker thread counts to one for these CPU checks. Native binaries, licensed assets and a prepared cache were already available. A bare core install cannot reproduce all these tests.

```sh
python developer/skills/verify.py
python -m unittest discover -s developer/skills
python -m pytest -q -p no:cacheprovider -n 2 --dist=loadfile --durations=8
ruff check --no-cache .
ruff format --check --no-cache .
mypy
mypy --strict developer/skills/*.py
python -m build --no-isolation
node --test extensions/kidepolku-workspace/tests/*.test.mjs
CHROMIUM=/usr/bin/chromium node tests/studio_modes.cjs
```

Build used the existing local toolchain. The wheel was installed offline with `--no-index --no-deps` into a fresh environment. The installed subset used the wheel ahead of any scientific provider paths, from outside the source checkout. These checks do not certify every operating system, plugin version, GPU configuration or candidate profile.
