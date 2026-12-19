# Analysis plan and blank report | Freeze before session 1

**Release** 0.2.0 · **Commit** ____ · **Protocol frozen** ____ · **Closed sessions** ____ / 15 · **Deviations** ____

The targets below are decision criteria. No participant outcomes are included. Keep codes, timed observations and coded responses private. Replace blanks only in a copy outside the repository.

## Decision before looking at responses

Proceed to planning one next pilot only when all 15 retained sessions are closed and all three conditions hold.

| Question | Pass threshold | Observed | Met? |
| --- | --- | --- | --- |
| Can a researcher install and obtain checked, real evidence? | At least 10 of 15 complete A and real B with a fresh installation in under 3,600 seconds | ____ | ____ |
| Do researchers recognize the faults after seeing the tool? | At least 84 of 105 assisted opportunities, exactly 80% or higher | ____ | ____ |
| Would they try this version on a real project? | At least 8 of 15 explicitly answer yes on the separate survey item | ____ | ____ |

Fresh means the participant installed the core during the session. A pre-existing working engine is allowed and counted separately. A facilitator takeover, prepared start, switch to a prepared environment or dry result cannot establish an installation-to-result success. Keep all of them in the primary denominator. Count standard prompts and also report successes with zero hints. Plan for 15 fresh starts so the gate is attainable. If the test window expires, record a timeout. The 22-minute A+B window gives a lower bound on success within an hour. It does not estimate what the remaining participants might do with the full hour.

If a gate fails, address the most frequent blocking usability or trust problem first. Rank by the number of people affected, then by scientific consequence. Recheck with new participants on a fixed version. A safety misunderstanding such as calling a dry run a measurement deserves correction even if all thresholds pass. The gates authorize considering a pilot only. Never infer engine correctness or automatic permission to submit jobs from them.

If the gates pass, compare the ranked requests with actual obstacles and day-14 use. A repeated need for scheduler integration supports a controlled CSC feasibility test. Repeated evidence of a need for topology or another execution engine supports an OpenMM feasibility study. If the leading need is something else, or the two are tied, test that need or clarify the tie before expanding.

## How to enter data

From the source root, copy the blank CSV to a private, approved folder outside the checkout. The commands below assume the parent folder is approved for private storage. Use a fresh folder and restricted permissions.

```bash
umask 077
mkdir ../validation-private
cp docs/validation/SESSION_DATA.csv ../validation-private/sessions.csv
python docs/validation/summarize.py ../validation-private/sessions.csv
```

Open the copy as comma-delimited UTF-8. Leave the header unchanged. Blank rows have only their assigned code. Complete each row offline before saving it in the analysis file. Run the final command after each batch. The script prints aggregate values and refuses unknown columns, duplicate codes and invalid categories. It performs no network operations. It is not a privacy filter. Never put prose or personal data into this CSV. Do not edit the committed template.

| Columns | Codes |
| --- | --- |
| `session`, `state` | One unused P01–P15 code. Set `closed` for every retained session, including failures. Do not close a withdrawn record |
| `route`, `engine` | `fresh`, `prepared` or `rescue`. Engine at use is `installed` during session, `present` beforehand or `absent` if unavailable |
| `install_failed` | 1 if any attempted required installation initially failed, otherwise 0. Include rescue as 1. Blank for prepared starts. Note core versus engine separately on the private sheet |
| `a_start_s`, `ready_s`, `a_end_s`, `b_start_s`, `b_end_s`, `c_start_s`, `c_end_s` | Whole elapsed seconds on one continuous stopwatch. Include waits. Leave a missing ready milestone or an unattempted B or C time pair blank. Log A start and end even if setup was blocked |
| `a_ok`, `b_ok`, `b_mode` | 1 if the assigned route was successfully demonstrated, else 0. Mode `real`, `dry` or `failed`. For unattempted B use 0 and `failed`. A successful dry B never counts toward the real gate |
| `a_hints`, `b_hints`, `c_hints` | Number of facilitator prompts per timed task, including 0. No prompts counted for standard printed instructions |
| `a_errors`, `b_errors` | Counts of distinct problems the participant found. Put details and permitted exact words only on the private notes sheet |
| `manual_01` … `manual_07`, `checked_01` … `checked_07` | 1 for a correct explanation and actionable fix before a content hint, 0 for an observed miss. Blank if unobserved. Never infer detection from printed text alone |
| `control_false_alarm` | 1 if participant reported an absent defect after the clean check, 0 for a correct interpretation, blank if unobserved |
| `clarity`, `trust`, `time_saved`, `reuse_intent` | 1–5 from the corresponding survey rows. Higher means clearer, more trusted, less perceived time or more likely to reuse. Blank for missing or cannot judge |
| `would_try` | `yes`, `no`, `unsure` or blank. Never turn a high rating into yes |
| `capability` | One top request from open item 3. Use `install`, `setup`, `analysis`, `cluster`, `openmm`, `other` or `none`. Leave unanswered blank. Keep the specific non-identifying need on the private sheet |
| `day14` | `yes` for a voluntary, independent second use with another setup, `no` for a reported non-use, blank for no reply or no follow-up |

Withdrawn sessions are erased, with no row retained. Recruit a replacement for an unused slot before applying thresholds. Never replace a failed session. Confirm the final counts after the withdrawal period.

## Completion, speed and support

Let N be the number of closed rows, including failures. At N below 15, report only descriptive counts. A blank denominator gives “unavailable”. Report missing observations explicitly. For each median, sort the values, take the middle value for an odd count, or the mean of the two central values for an even count.

| Metric | Calculation | Result |
| --- | --- | --- |
| Primary completion | Fresh A=1 and B=1 and mode real and B end − A start < 3600, divided by N | ____ / ____ |
| Real by route | Count A+B successes with real evidence by fresh, prepared and rescue, divided by all attempts in each route | ____ |
| Dry navigation | Successful dry B divided by N, shown separately | ____ |
| Overall onboarding time | Median of B end − A start among successful fresh real A+B pairs. Show count and range | ____ s |
| Post-install target | Same pairs, median of B end − ready. Count values strictly below 900 seconds over N. Also show over completed pairs | ____ s, ____ / ____ |
| Installation failures | Sum of install_failed divided by fresh + rescue attempts. Split by engine presence and note recovery | ____ / ____ |
| Unassisted | Primary successes with a_hints + b_hints = 0 divided by N | ____ / ____ |
| Prompt burden | Sum of all task hints, plus median per task and number receiving any help | ____ |

| Task | Passed / N | Median finish − start for timed attempts | Timed n | Timeouts | Total hints | Errors found |
| --- | --- | --- | --- | --- | --- | --- |
| A | | | | | | |
| B real | | | | | | |
| B dry | | | | | | |
| C, ≥6 assisted and control correct | | | | | | |

For the B breakdown use mode-specific subsets and report failed B separately. The script prints pooled B times. Use the template for the route breakdown, ranges and qualitative review.

## Detection and incremental value

Assisted detection rate = sum of all seven checked columns divided by 7N. A blank adds no success to this conservative gate. Also report observed-only rates and the number missing. Use only pairs with two observed answers for the before/after comparison. Count recovered cases (0→1) and lost cases (1→0). Net paired change in percentage points = 100 × (recovered − lost) / observed pairs. Do not call a blank manual answer a recovery.

| Case | Manual hits / observed | Assisted hits / observed | Recovered | Lost | Main misunderstanding |
| --- | --- | --- | --- | --- | --- |
| 01 Unit expression | | | | | |
| 02 Periodic overlap | | | | | |
| 03 Seed | | | | | |
| 04 Step size | | | | | |
| 05 Charge | | | | | |
| 06 Adapter support | | | | | |
| 07 Wrong evidence | | | | | |
| Clean control | — | False alarms / observed | — | — | |

Use 01–05 for comparison with ordinary setup review. Show 06–07 separately. If no comparable misses become hits, do not claim incremental error detection even with a high absolute rate. The second pass benefits from extra time and first-pass exposure. This comparison cannot establish a causal advantage over writing native inputs.

## Reuse and priorities

| Measure | Formula | Result |
| --- | --- | --- |
| Four survey scales | Median and counts at 1, 2, 3, 4 and 5 for each item. Include nonresponse | ____ |
| Stated reuse | Count of 4 or 5 on reuse_intent / answered ratings | ____ |
| Real-project willingness | Explicit yes / N, with no, unsure and missing shown | ____ |
| Repeat behavior | Day-14 yes / replies and yes / N, with no reply count | ____ |
| Requested capability | One vote per person. Sort by count descending. Preserve ties. Separate none and missing | ____ |

| Rank | Single need | Count | Observed task or failure supporting it | Next test |
| --- | --- | --- | --- | --- |
| 1 | | | | |
| 2 | | | | |
| 3 | | | | |

**Decision** ____  **Evidence against that decision** ____  **Main threat to interpretation** ____  **Next small test** ____
