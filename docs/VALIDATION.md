# Researcher validation | Kidepolku 0.2.0

This is the Milestone 2B protocol for 15 researchers. No participant data has been collected. It supersedes the earlier planning-only protocol. The new primary task ends with a local LAMMPS measurement. A water check, batch template or prepared argon input alone cannot count as a real result. The seven cases give 105 opportunities. Do not pool scores with the earlier eight-issue design.

## Prepare before inviting anyone

1. Freeze the [decision rules](validation/RESULTS_TEMPLATE.md), release commit, platform and help policy. Keep every session on this version. Record deviations privately.
2. Arrange 15 independent sessions. Aim for five early-career Python users with some simulation exposure, five routine MD users across LAMMPS, GROMACS and OpenMM, and five regular HPC/Slurm users. Choose one primary group per person during recruitment. Seek different labs and skeptical users. Keep only aggregate recruitment counts.
3. Invite using [one of these messages](validation/RECRUITMENT.md). No mass mailing or recruitment through an evaluator who controls the participant's work. Confirm applicable institutional requirements and the [privacy terms](validation/CONSENT_AND_PRIVACY.md) before recruitment.
4. Rehearse on a clean copy. Arrange a fresh installation attempt for all 15, with a separate prepared fallback. Test the fallback first. Store records outside Git. Only share the [quick-start](RESEARCHER_QUICKSTART.md) and [review cards](validation/REVIEW_CARDS.md) at the indicated times.
5. The first three sessions may count if the protocol remains fixed. If a material change is needed, label them as pilot observations, keep them separate and restart the 15-person study. Never replace participants because they struggled.

## Run and interpret

Use the [session script](validation/TASKS.md), [observation sheet](validation/SESSION_NOTES.md), [interview](validation/INTERVIEW.md) and [survey](validation/SURVEY.md). Keep the [live demo](validation/DEMO_5_MINUTES.md) separate until scoring ends. Transfer only codes into a private copy of [SESSION_DATA.csv](validation/SESSION_DATA.csv) and follow the [analysis instructions](validation/RESULTS_TEMPLATE.md).

The optional day-14 check distinguishes stated interest from another actual use. A small convenience sample can identify barriers and repeated needs. It cannot establish market demand, prove better physical models or measure cluster throughput.

## Validation change log

No blocking defect in the 0.2.0 engine, water example or public API was found during the preparatory run. No product fix was applied. All seven intentional failures are isolated in the exercise scripts. Warnings stop these scripts for observation only. If a participant later hits a blocker, record the affected task, reproducible public inputs, version, minimal fix and regression test. Keep observations from changed versions separate.
