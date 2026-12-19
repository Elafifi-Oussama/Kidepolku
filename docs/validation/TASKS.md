# Facilitator script | 60 minutes

Use this sheet privately. Do not send the answer key or demo before the session. Use one fresh source copy per person, fixed inputs, a local CPU and the same installation instructions. Set aside a separate, pretested fallback with Kidepolku and LAMMPS installed. No login, allocation or scheduler is used. Do not run downloaded scripts from participants.

**Before the clock starts** make a private copy of [the notes sheet](SESSION_NOTES.md) and assign one unused code P01–P15 at random. Use elapsed seconds on one continuous stopwatch. Collect no identifying timestamps. Prepare the [quick-start](../RESEARCHER_QUICKSTART.md) and [manual review cards](REVIEW_CARDS.md) separately. Keep the answer key closed on the participant's screen.

| Session minute | Activity | Duration |
| --- | --- | ---: |
| 00–03 | Consent and orientation | 3 min |
| 03–13 | A. Environment and checked water setup | 10 min |
| 13–25 | B. Argon definition, execution and evidence | 12 min |
| 25–40 | C. Manual review, tool-assisted review and control | 15 min |
| 40–55 | Semi-structured interview | 15 min |
| 55–60 | Private survey and close | 5 min |

These are allocations, not measured performance. Advance immediately after A so waiting does not inflate the A+B timer. If A or B stalls, use the shared window through minute 25. Start C early if both finish early. Do not coach to fill time. A participant who finishes early may leave early.

## Consent and assistance

Read [the consent statement](CONSENT_AND_PRIVACY.md) and obtain separate choices for participation, short quotes and day-14 contact. Stop if participation is declined. Say “We are testing the tool. Please think aloud if comfortable. Use only these files and tell me when something is unclear. There is no penalty for stopping.”

For **each** task mark start, finish, outcome, hints, errors discovered and any confusing message with the participant's exact non-identifying words if permitted. Record what you saw separately from what was said. The supplied instructions are available to everyone. Reading them is not a hint. In A and B wait 90 seconds after a stall or until help is requested. First say “Which step are you on?” A second hint can point to the relevant troubleshooting row. Count each prompt. If you type commands or give the answer, score the affected task as failed and record the recovery separately. Never silently fix the input.

## A | Installation and water

Hand over the quick-start. Start A immediately before the first installation or activation instruction. Say “Prepare Kidepolku and a local engine if available. Check the water setup. Show me what the density means, and how you can tell what actually ran.”

- Mark `ready_s` when the version works and the chosen engine is checked, or when the participant explicitly chooses a dry route. This is the start of the post-install clock, before the water check.
- Log the first failed install attempt even if fixed. If installation is still blocked at session minute 10, offer the prepared environment, label the route `rescue` and keep the clock running. A prearranged prepared start is `prepared`.
- **Pass A** when the participant shows version 0.2.0, a successful water check, identifies approximately 33.57 molecules/nm³ as N/V and shows evidence that no dynamics or submission occurred. Mark A end. A failed installation remains visible even if the fallback works.

## B | One local run

Say “Define the 216-site argon example. Show me the box, placement, temperature and seed you used. Run it locally if possible. Find the mean temperature and pressure, what the ± terms mean, and a way to trace them back to raw data.”

Ask the participant to reproduce the atom and grid lines in the active interpreter or in a scratch copy of the example. They may use the quick-start. Inspect the resulting count and have them show the matching definition in the script they execute. Use the supplied NVT example with 20,000 steps. No parameter tuning is required.

- **Real pass** requires the 6 × 6 × 6 arrangement, 2.2 nm cell, 85 K and seed 42, plus a newly produced `local-execution` record. Ask for the two means with units, block standard errors, seed, LAMMPS version and a raw-file hash. Have them trace C2 to R2 in the draft or linked JSON. Exact agreement with a reference number is unnecessary.
- **Dry pass** requires a generated plan, identification of its mode and input files and a clear statement that no new observations exist. Have them locate temperature, pressure and uncertainty in the [separate reference report](../LAMMPS_VERIFICATION.md) and identify the seed in their own plan. This measures navigation only.
- Record failed or absent output, skipped steps and use of fallback. Stop the A+B clock as soon as the evidence is demonstrated. If time runs out at minute 25, mark the unfinished task failed and timed out. This is a conservative test of the one-hour target. A timeout alone cannot show whether someone would have succeeded with a full hour.

## C | Seven faults and one clean control

**25–30, manual pass.** Show only the review cards. Say “Review these proposed inputs as you normally would before approving a run or reporting a result. Some may be fine. For each, tell me what you would change, if anything, and why.” Do not disclose the fault count. Allow usual offline references. Do not run inputs or reveal feedback. Lock in all answers before the next pass. Use the printed order for odd codes and the reverse order for even codes.

**30–38, assisted pass.** Say “Now review the corresponding checks. For each, explain what the message means for the science and propose one action. Decide whether the setup can proceed.” Run the commands individually in the activated environment. Reverse the manual order. Each numbered program is check-only. Four errors and three warnings produce intentional exit code 1. The ordinary CLI still permits warnings. The unmodified water check is the control. Do not chain exercises with `&&` or run them in a shell configured to exit on the first failure.

```bash
python examples/validation/case_01.py
python examples/validation/case_02.py
python examples/validation/case_03.py
python examples/validation/case_04.py
python examples/validation/case_05.py
python examples/validation/case_06.py
python examples/validation/case_07.py
kidepolku check examples/water_check.py
```

**38–40, scoring.** Each pass gets 1 only for naming the issue, explaining its consequence and suggesting a defensible remedy before a content hint. A printed warning by itself earns no credit. Score an incorrect answer or one supplied after a hint as 0. Leave an unattempted case blank and record the reason. A procedural hint may point to the command list. Record every hint. Mark C successful at six or more assisted detections and a correctly interpreted control. The study decision uses individual detections, independent of this task label.

### Answer key for the facilitator

| Card and file | Finding to expect | A defensible explanation and action |
| --- | --- | --- |
| 01 | Incompatible units | Adding fs to nm cannot define a length. Remove the time term or use an intended length correction |
| 02 | `overlap` | Opposite faces are adjacent under periodic boundaries. The gap is 0.02 nm, below 0.05 nm. Move a site and check again |
| 03 | `seed.missing` | The random initialization cannot be traced. Set and record a positive seed, for example 42 |
| 04 | `timestep.large` | 100 fs exceeds the argon screening threshold. Reduce it and check energy drift before production |
| 05 | `charge.net` | Eight charges of +0.1 e give +0.8 e. Verify the intended neutral input. Never remove a scientifically intentional charge simply to silence a warning |
| 06 | LAMMPS NPT unsupported | Kidepolku 0.2.0 cannot render this request. Native LAMMPS has NPT. Use an appropriate validated workflow, or NVE/NVT only if the question permits it |
| 07 | `claim.unregistered` | The claim uses the other study's result. Link the original registered object for this study. Matching numbers do not establish provenance |
| 08 | Water control | The specification passes and remains a dry run. Requesting further physical validation is reasonable. A false alarm means asserting a specific setup defect that is absent |

The first five cases correspond to scientific setup review. Case 06 measures adapter awareness and 07 measures research traceability. Keep them separate when comparing with direct workflows. A second look and fixed manual-first order may explain some gains.

## Interview, survey and close

Use [INTERVIEW.md](INTERVIEW.md) for 15 minutes. Then offer the [survey](SURVEY.md) privately for four minutes. In the last minute confirm withdrawal instructions and optional follow-up. Explain any unresolved safety misunderstanding. Transfer only codes to the private CSV copy using [RESULTS_TEMPLATE.md](RESULTS_TEMPLATE.md).
