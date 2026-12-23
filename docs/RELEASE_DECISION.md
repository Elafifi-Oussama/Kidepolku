# V34 · Local release decision

**HOLD v1.0.** Keep `0.3.0.dev0` for local evaluation. The [V33 report](CANDIDATE_VERIFICATION.md)
at `fa4cd639bb3b1c2b40e5a8d8f7918ea818862197` supports specific technical
checks. There are **zero independent researcher trials**. No walkthrough
or cohort report was available. No user success, failure, time saving or
adoption rate can be estimated. This review grants no submission or
publication authority.

## Done locally

- Reviewed all 80 method dispositions, 14 bounded profiles and 46
  test-file hashes. The V32 snapshot passed 741 distinct tests, including
  the clean-install jobs. The V33 checkout added three reporting checks.
  The latest checkpoint records the final count separately.
- Tested small LAMMPS, OpenMM and GROMACS controls, labelled analysis
  fixtures, a single isolated ligand, provenance and corruption refusals.
  See [the matrix](METHOD_COVERAGE_MATRIX.md) before choosing a provider.
- W01 passed 26 offline checks. The browser boundary and FirecREST were
  simulated. The packaged Python core never needs the browser extension.

## Evidence still missing

| Gate | Decision rule | Evidence here |
| --- | --- | --- |
| [Historical pilot](validation/RESULTS_TEMPLATE.md), version 0.2.0 | 15 closed sessions. At least 10/15 fresh real A+B completions under 3,600 s, 84/105 assisted fault detections and 8/15 explicit positive intent responses. | 0 closed. Numeric outcomes unavailable. The blank kit is a template. |
| Candidate field study | Freeze a distinct revision, tasks and new cohort. Repeat the three targets above. | Blocked. No independent summaries. |
| [Language task](research/LANGUAGE_USABILITY.md) | Proposed separate target of at least 12/15 correct, unassisted real runs in under 900 s in a prechecked environment. | Blocked. No timed tasks. |
| [Each proposed workflow](METHOD_TESTING_STRATEGY.md) | At least two successful independent walkthroughs without facilitator intervention. Change a setting, diagnose a planted error and locate native evidence. Resolve all critical misconceptions. | Blocked for every profile. Automated examples cannot substitute for participants. |

The unchanged aggregate tool reports the following on the committed blank file.

```bash
python docs/validation/summarize.py docs/validation/SESSION_DATA.csv
```

```text
No closed sessions. Decision pending.
```

For reproducibility, these SHA-256 values identify the inputs to this
decision. The first file contains fifteen unfilled slots. Private responses
must never replace it. The threshold tests use synthetic observations only.

| File relative to docs | SHA-256 |
| --- | --- |
| `validation/SESSION_DATA.csv` | `6b8090430e69877a8f8eacffc1b738721a3c937cd30977c8a7b55f357c33ae5c` |
| `validation/summarize.py` | `b2c26ac750ed20196f270c6cdd7a5c88ce9d7fa6ddd211e1b75d9f7d0a41330e` |
| `validation/RESULTS_TEMPLATE.md` | `7e1cfae3a3b182d8fae0784da3b862858ee7b1bd2449c4be069f8db48cef9155` |
| `research/LANGUAGE_USABILITY.md` | `9540d01259e7a7993fdf007ab5f74bba7860aa94ddb7071677fbf0833814ecbb` |
| `METHOD_TESTING_STRATEGY.md` | `f8eccf4229a6c362c3eca83d528b5f603cb4f13bf8fb9bd555437bf86095f1b0` |
| `CANDIDATE_VERIFICATION.md` | `b1fc1b900b811fba4a4bccdb3892112baeb87b79e4c4ad966252fb8112b4725e` |

## Owner decisions and independent checks

1. **Study scope.** Select the workflows for evaluation. Freeze commit, platform,
   guide, scoring and assistance policy before the first session. Follow
   [consent and privacy](validation/CONSENT_AND_PRIVACY.md) and store coded
   records outside Git. Keep pilot and candidate cohorts separate. Preserve
   failures, separate dry runs and never pool assisted language results.
   Review the anonymised aggregates and critical findings before reconsidering
   release. Keep 18 January through 5 February 2027 inclusive free of sessions,
   feature work, monitoring and release deadlines.
2. **Local Chrome.** Managed Chromium refused unpacked loading. On a permitted
   desktop profile open `chrome://extensions`, enable **Developer mode**, choose
   **Load unpacked** and select `extensions/kidepolku-workspace` in the source
   checkout. Pin and open the panel. Check local previews, file rejection,
   saving and the locked Jobs view using the extension README checklist.
3. **Optional read-only FirecREST check.** Only on the owner's trusted local
   installation, choose the correct centre and **Connect → Open official token
   page**. Keep sign-in on the official site. Use the masked extension field
   only. Choose **Start session → Jobs → Refresh**, inspect an existing job if
   available and compare a permitted small file's digest. Check alerts and
   **Session → Forget token**. Do not send credentials, identifiers or private
   output to anyone. No job submission is needed to check read access.
4. **Separate deployment decision.** Keep MPI experimental until an authorised
   owner obtains real one-rank and parallel plugin timings, matching controls
   and scheduler accounting. Use the [Roihu screen](NEON_PRESSURE.md#roihu-benchmark)
   before considering any larger run. The proposed 20,000 core-hour ceiling
   and per-run limit below 24 hours confer no allocation or spending approval.
5. **Rights.** Keep the original GPL-2.0-only Ne₃ plugin external. Retain the
   attributed CC BY 4.0 table and database-specific terms. Defer Gaussian,
   Schrödinger and Desmond until a documented need, a separate licensed
   installation and review of permitted interoperability and file rights.
   No licence or credential belongs in this repository.

## Deferred claims

No general protein repair, arbitrary DCD identity recovery, general force-field
conversion, binding affinity, general NPT equivalence, equilibrium certificate,
forty-run neon pressure reproduction, Green–Kubo viscosity, automatic article
reproduction or cluster scalability claim follows from this work. Passing a
future technical or numerical screen still requires a separate release review.
