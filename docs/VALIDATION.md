# Validation with 15 researchers

This is a proposed pilot. No participant results have been collected. The central decision is whether researchers can catch an expensive setup error, understand its significance and prepare a reviewable job plan with less effort than their current workflow.

## Recruitment and safeguards

Recruit five early-career researchers with basic Python and limited simulation experience, five routine molecular simulation users and five people who routinely prepare Slurm jobs. Include different engines and at least two labs in each group where feasible. Record prior Python, Slurm, engine and CSC experience. Avoid counting one person in multiple groups.

Use a sandbox with Python 3.11+, a clean checkout and the same dependency cache on every machine. Give each person an anonymous ID from P01 through P15. Get permission for notes and for a follow-up at day 14. Do not collect project IDs, credentials, unpublished structures or recordings by default. Allow withdrawal. Record only task times, outcomes, assistance and consented comments. Use the supplied water fixture and a second synthetic geometry for comparison. No access to a cluster is needed.

## Interview before the demonstration

1. Walk me through your most recent simulation from structure file to first usable result.
2. Which setup error most recently cost you time or allocation? When and how did you discover it?
3. How do you check units, partial charges, geometry and timestep today?
4. Which parts of the scheduler script change between systems? What do you copy from an earlier study?
5. How would a colleague recover the inputs, software versions, seed and uncertainty behind one figure?
6. What would make you reject an automated warning even if it appeared serious?

## Session script, approximately 55 minutes

**Minutes 0–8.** Obtain consent, ask the interview questions and record experience. Say “We are testing the software. Please think aloud. Stop if anything asks for real credentials or submission.”

**Minutes 8–23.** Give the participant the README and source checkout. Start the clock at the installation instructions. Ask “Prepare the water example, tell me the number density and show me what was actually executed.” Allow independent work first. Record every hint and its time. A successful answer identifies 1,000 molecules, about 33.57 molecules/nm³ and no calculated trajectory. Keep failures in the denominator. Record timeouts separately and allow a 60-minute follow-up attempt to test the one-hour onboarding goal.

**Minutes 23–35.** Run the fault tasks below. Use separate copies so one blocking error cannot conceal another. Ask the participant to identify, explain and correct each problem. Record the first notification, their interpretation and whether they corrected it before planning. Include one clean control.

**Minutes 35–45.** Compare a local batch-template task under two conditions. Give IDs P01–P08 their usual tools first and P09–P15 Kidepolku first. Swap the two fixture descriptions between conditions. Match the requested node count, wall time, placeholder, seed and ensemble across methods. Start from a validated setup for each method. Stop at a saved script with the required fields, a print-only body and a successful `bash -n` check. Cap each task at five minutes. Do not type a submission command. This measures template preparation only.

**Minutes 45–50.** Demonstrate the reference workflow after measuring independent performance. Say “This density is calculated from the specified box. Show me where the evidence, seed, versions and assigned charges appear. Which additional inputs would be required for a real pressure measurement?”

```bash
kidepolku --version
kidepolku check examples/water_check.py
python examples/water_check.py
bash -n water-output/water.sbatch
python -c 'import json, pathlib; p=json.loads(pathlib.Path("water-output/provenance.json").read_text()); print(p["mode"], p["seed"], p["versions"], p["research"]["claims"])'
```

Open the draft and template side by side. Point out R1, the claim link, the zero conditional uncertainty, the fixed placeholder and absence of an engine command.

**Minutes 50–55.** Ask “Which feedback changed what you would have done? What looked more reliable than it was? Which step would you reuse next week? What is the smallest real engine workflow worth testing?” Ask for an optional second session using a nonsensitive input.

## Fault tasks and expected outcomes

| Fixture change | Expected interpretation and correction |
| --- | --- |
| Set the timestep to `1 * nm` | Length cannot serve as time. Restore a duration |
| Remove grid placement | Coincident coordinates. Place distinct molecules |
| Change all O charges to `-0.8 * e` while keeping the H charges | Net charge warning. Restore the verified charge model |
| Set `10 * fs` and remove the seed from both objects | Two separate warnings. Review stability and supply a reproducible seed |
| Add a target pressure to NVT | Fixed volume conflicts with pressure control. Remove the target or change the ensemble |
| Remove uncertainty and remove the evidence link | Incomplete result and unsupported claim. Restore a justified uncertainty and link the exact result |
| Unmodified water fixture | No blocking problem. Explain why a clean check cannot certify liquid equilibrium |

There are eight seeded issues per participant and 120 opportunities overall. Also ask what would happen if an XYZ file written in nm were read as angstroms. Score this separately as a limitation-awareness question. Correctly dimensioned but mislabeled coordinates may evade detection.

## Metrics and decision thresholds

| Measure | Definition | Pilot target |
| --- | --- | --- |
| Time to first success | Installation start through correct interpretation of the generated files, with help and timeouts reported separately | At least 12/15 unaided within 15 minutes and 14/15 within an hour |
| Errors caught before planning | Seeded errors correctly identified and explained before attempting a plan divided by 120. Separately count successful fixes, software misses and false alarms on clean inputs | At least 108/120 recognized, at least 12/15 for each blocking rule and no software error on the clean control |
| HPC template setup time | Within-person percentage time saving for completed pairs. Report median and range, and both completion counts. A timeout is a failure, never a zero-second result | At least 12 complete pairs and median saving of 30% or more |
| Repeat usage | Day-14 count who independently check a second input outside the coached session. Accept a voluntary redacted summary and record nonresponses | At least 8/15 repeat users |
| Safety comprehension | Can distinguish the plan and imposed density from a simulated trajectory and a measured physical result | All 15 by session end |

Use a row per person and task with fields for ID, cohort, tool order, fixture, seconds, hints, issue code, recognized, corrected, false alarm, completed, explanation and follow-up. Report individual counts and medians by group. Fifteen participants can expose recurring usability problems. This sample cannot establish population-wide demand.

If any participant leaves believing that dynamics ran, revise the plan and draft wording before adding execution. If onboarding or recognition misses its threshold, fix the two most frequent obstacles and repeat those tasks. If most participants understand the checks but decline reuse, investigate that gap before spending effort on a compiler or multiple engines.
