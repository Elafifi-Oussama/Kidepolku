# Evidence-first development proposals

This is a decision aid for the owner. It does not amend the [official 80-method roadmap](../../docs/METHOD_ROADMAP.md), change a matrix cell, start an implementation or authorize new spending. The [release hold](../../docs/RELEASE_DECISION.md) takes precedence. Keep 18 January through 5 February 2027 inclusive free of sessions, feature work, monitoring and release deadlines.

## First decision

**Recommend a single offline M47 evidence report.** Existing tests have the physics and independent readers. What is missing is one compact result a researcher can inspect, repeat and challenge without mining test logs. The [manual rehearsal](VERIFICATION.md) uses existing code. A future automated report still needs owner review.

1. Freeze the checkout, `backbone.pdb`, `backbone.dcd` and `backbone.dcd.atoms.json` with hashes. Require matching ordered identities, five times in ps and no guessed images. Use zero-based reference frame 0, all 12 sites, equal weights and explicitly separate raw and fitted values.
2. Emit a local record containing method, weights, transform, sample times, both nm series, expected results, reader versions, hashes, maximum errors with indices, provenance and the short-series warning. No SEM for this fixture.
3. Reuse [the existing bounds](../../tests/test_rmsd.py). Require the raw sum control within 10⁻¹⁴ nm, rigid fit below 10⁻¹² nm, reflected fit above 0.05 nm and every independent difference below 10⁻⁶ nm. Assert a broken map is rejected before measurements and a missing independent provider is visibly unverified.
4. Replay twice. Require matching scientific fields and hashes, including an independently parsed export. Stop at a failed control, unapproved tolerance change or ambiguous mapping. Do not modify the historical candidate manifest. Present the result to the owner before any UI or wider automation.

A later researcher exercise should ask a participant to change one option, diagnose a planted error and find the original evidence. Freeze scoring and consent before recruiting. A developer rehearsal earns zero participant credit. There is no scheduled session.

## Ranked opportunities

Scores are planning judgments, not benchmarks or demand statistics. Use seven ordinal inputs from 1 to 5 in the order **impact, feasibility, novelty, development cost, compute requirement, risk, validation readiness**. Higher means more of each. Cost ranges from a small local check to a multi-provider development effort. Compute ranges from a fixture to an external allocation. Risk includes scientific misinterpretation and data rights. Readiness is highest for a checked independent control. Score = `2I + 2F + N − C − H − 2R + 2V`. A good score cannot override a missing licence, scientific prerequisite or owner decision.

**Now** means a bounded check using existing local evidence is feasible. **Pilot** requires an isolated protocol and new controls. **Research** requires prior scientific or engineering work. Every row is a proposal, including rows that use existing features.

| Rank | Horizon | Opportunity | I · F · N · C · H · R · V | Score | First measurable gate and boundary |
| ---: | --- | --- | --- | ---: | --- |
| 1 | Now | Automated scientific benchmarks | 5 · 5 · 3 · 1 · 1 · 1 · 5 | 29 | One M47 evidence record joining ordered mappings, expected and measured errors, reader versions and a deliberately broken mapping. Stop if a skipped reader appears as success. |
| 2 | Now | Classical MD | 5 · 5 · 2 · 2 · 1 · 1 · 5 | 27 | Compare the same argon M38 initial state across three existing providers with one recorded unit and shift ledger. Require the current force and energy bounds. Stop on model mismatch. |
| 3 | Now | Advanced trajectory analysis | 4 · 5 · 3 · 2 · 1 · 1 · 5 | 26 | Evaluate an upper-triangle, pairwise M47 test oracle for five saved frames. Require symmetry, zero diagonal, frame-0 agreement and mirror refusal of a perfect fit. Stop before a new public API. |
| 4 | Now | Protein and ligand geometry | 4 · 5 · 2 · 2 · 1 · 2 · 5 | 23 | Reconcile the six fixed residues and ten existing geometry exports with one recorded, frame-indexed Studio view. Refuse mismatched parents or residue order. Keep short series descriptive. |
| 5 | Now | HPC workflow review | 4 · 4 · 2 · 2 · 1 · 2 · 5 | 21 | Replay existing offline timing fixtures and plugin-failure test. Require HOLD on bad parity, budget or rank count. No job generation beyond existing fixtures and no submission. |
| 6 | Now | Electronic structure analysis | 4 · 4 · 3 · 2 · 2 · 2 · 4 | 19 | Check gradient-to-force sign and length conversion in one matched closed-shell calculation with two displacement sizes. Stop on inconsistent multiplicity, basis or failure to converge. |
| 7 | Pilot | Spectroscopy | 4 · 4 · 3 · 3 · 2 · 2 · 4 | 18 | Audit a single harmonic water control. Recover three internal modes after projecting rigid motion. Compare mass-weighted Hessian and dipole conventions. Do not equate harmonic predictions with a measured spectrum. |
| 8 | Pilot | Monte Carlo | 3 · 4 · 4 · 3 · 1 · 3 · 4 | 16 | Study a two-state analytic Boltzmann distribution. Check detailed balance and independent-seed interval coverage under a predeclared sampling plan. No production sampler. |
| 9 | Pilot | Density functional theory | 5 · 3 · 3 · 3 · 3 · 3 · 4 | 15 | Sweep a single isolated PBE control over basis, cell and grid separately with frozen potential files. Require a predeclared force plateau. Stop if an engine changes the physical model. |
| 10 | Pilot | Free energy | 5 · 3 · 4 · 4 · 3 · 4 · 3 | 11 | Test an analytic offset between harmonic states with a separate reference and multiple seeds. Require overlap, sign reversal and uncertainty checks. Block any affinity interpretation. |
| 11 | Research | Materials science | 4 · 2 · 4 · 4 · 4 · 4 · 3 | 6 | Propose a rights-cleared small reference cell with a converged volume and stress derivative. Stop before general solids support if symmetry, k mesh or boundary conditions are unsettled. |
| 12 | Research | Enhanced sampling | 4 · 2 · 5 · 4 · 4 · 5 · 2 | 3 | Use a toy double well with declared bias, reweighting and independent repeats. Recover the analytic distribution in visited regions. No rate claim or extrapolation across unsampled barriers. |
| 13 | Research | Ab initio MD | 5 · 2 · 4 · 5 · 5 · 5 · 2 | 2 | First demonstrate converged static forces and a short local energy-drift convergence plan at two timesteps. Stop at SCF failures or missing cost approval. Static DFT alone provides no dynamics evidence. |
| 14 | Research | Machine-learned potentials | 4 · 2 · 5 · 5 · 5 · 5 · 2 | 1 | Require vetted model format, provenance, redistribution terms and a disjoint test set. Reconcile energy, force and stress conventions. Stop if out-of-domain examples pass without a warning. |

## How to run one approved increment

| Step | Evidence to keep | Stop if |
| --- | --- | --- |
| Research | Primary reference and DOI, versioned engine manual, rights, method ID and one falsifiable observable | No reliable reference or unresolved redistribution terms |
| Design | Units and equations, physical assumptions, input domain, resource cap, independent oracle and predeclared tolerances | Unknown conversion, ambiguity or scope change |
| Implementation | Minimal change, immutable inputs, optional provider behind a capability gate, visible native files and hashes | A silent default, new required dependency or side effect appears |
| Testing | Known-answer regression, planted failure, property or invariance test, changed-path tests, full suite, lint, formatting, strict typing and clean wheel | Regression, unreported skip or altered prior evidence |
| Scientific validation | Independent values, signed and absolute errors, worst case, precision and applicable performance measurements. For ensembles add sampling and replica evidence | A shared implementation masquerades as independent, or a numerical or sampling criterion fails |
| Security review | Review file and subprocess boundaries, untrusted inputs, credentials, personal data and third-party rights. Account for all changed files | Unnecessary authority, unreviewed content or unlicensed assets |
| Documentation | One runnable example, limitations, method status, failure cases and exact reproduction commands | A claim exceeds the evidence |
| Owner review | Local revision, table of results, open risks and one decision | Approval is pending. No automatic release, push or remote action |

Use the [skill menu](README.md) to choose one primary procedure and only the supporting checks needed. The numerical and trajectory reviews favor a small independent oracle. The LAMMPS and MD reviews favor protocol parity over broader claims. The release review keeps walkthroughs distinct from laboratory and cluster work.

## Starting evidence for future research

Use the [catalogue](../../docs/METHOD_CATALOGUE.md), [testing strategy](../../docs/METHOD_TESTING_STRATEGY.md) and their cited sources before adding any scope. Useful starting points include [Kabsch](https://doi.org/10.1107/S0567739476001873), [equilibration diagnostics](https://doi.org/10.1021/acs.jctc.5b00784), [MBAR](https://doi.org/10.1063/1.2978177), [Metropolis sampling](https://doi.org/10.1063/1.1699114) and [MD uncertainty practices](https://pmc.ncbi.nlm.nih.gov/articles/PMC6286151/). These references guide protocol design. No pilot or research row has been validated by this integration.
