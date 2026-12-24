# Learn in Kidepolku Studio

Use this short exercise to discuss how a student makes a simulation decision.
Students use the mouse, keyboard or touch controls. They do not have to write a
program or install a simulation engine. For installed Studio, follow the
[setup instructions](STUDIO.md) and start `kidepolku studio --offline`.

## Try the exercise

1. Open **Learn** in the top navigation. A separate teaching structure opens.
   Your current molecule and calculation settings stay unchanged.
2. Select atoms directly, or use the labelled buttons. Press **Check answer**
   to commit the choice and see a worked explanation. Each question earns
   one point on that attempt. Close and reopen Learn to resume at the next
   unanswered question. Reloading clears the attempt.
3. At **See practice report**, expand the rows to revisit any answer. You may
   describe any AI help you used. This step is optional and cannot change the
   score. Save the report before starting a new attempt.
4. Choose **Save printable report** and open the downloaded HTML file to read
   or print it. This standalone report contains no JavaScript and no private
   Studio link. **Export practice report · JSON** provides the structured data.

| Exercise | What to look for | Evidence |
| --- | --- | --- |
| Measure a bond angle | Select either hydrogen, the central oxygen, then the other hydrogen. This geometry gives 102.55°. | [Example structure](../examples/water.pdb), converted from Å to nm |
| Convert distance | 0.968 Å becomes 0.0968 nm. | Exact length conversion |
| Read an IR spectrum | Identify the strongest line by integrated intensity. | [Calculated water lines](INFRARED.md) rounded to 0.01 cm⁻¹ and 0.001 km/mol |
| Set the run length | Halving the time step doubles the required steps for a fixed duration. Repeat attempts alternate between 20 and 10 ps. | 1 ps = 1000 fs |
| Assess a temperature trace | Explain why 401 correlated readings may give only about 10 effective samples. | [Recorded caffeine run](SOLUTION.md), including startup |

The angle and IR questions use different water geometries. The first uses
the example PDB coordinates. The spectrum uses a separately optimized water
molecule. Neither number is a universal property of every water model.

## Teaching use

Publish the course rules for assistance before the exercise. After practice,
ask the student to change one condition and explain the consequences.
For example, ask how many steps are needed for 10 ps at 0.5 fs, then ask
whether saving output twice as often would double the independent evidence.
Look for a distinction between the integration step, the sampling interval and
the correlation time. The discussion is deliberately ungraded by Studio.

These tasks are formative. The answer key is available in the local software,
attempts are repeatable and files are editable. A correct answer does not
establish independent work. Avoid using the score or the disclosure alone for
grades, discipline or allegations of misconduct. There is no identity check,
proctoring, university mandate or automatic submission.

## What AI disclosure measures

**Learn** counts five questions. For a completed simulation choose **Results**,
open the calculation, then **AI disclosure**. This separate form counts five
stages of a research workflow, from study design to reporting. Choose one main
role per task. Multiple interactions within the same task still count once.
An inapplicable research stage can be excluded explicitly. Quiz questions
cannot be marked inapplicable.

| Declarations | Display |
| --- | --- |
| AI help on two questions and explicit no help on three | 2 of 5 tasks (40%) |
| AI help on one research stage, no help on two, two inapplicable | 1 of 3 applicable stages (33.3%) |
| One or more applicable tasks undeclared, or none applicable | Percentage withheld, JSON value `null` |

This is a voluntary statement about the number of tasks with reported
assistance. It cannot determine the fraction of a student's ideas, code,
time or text produced by AI. Explicitly reporting no AI help on all applicable
tasks gives 0% reported assistance. It does not prove that no tool was used.

The forms remain in the current tab. They send no answers or declarations
to a server and do not read the clipboard, monitor typing, contact external AI
services or infer authorship from writing style. Exporting saves a local file.
Choose what to share according to course policy and review disclosures before
sharing. A user can edit them in the tab and export again.

## Link a statement to a research result

Download both **Result + provenance** and **Export disclosure JSON**.
The second file contains the result filename and the SHA-256 digest of the
exact first download, without copying the molecular data. Check it with
`sha256sum` or `Get-FileHash` before editing or reformatting the original.
The digest checks file correspondence only. It cannot authenticate the
declarant or establish whether a statement is true. Recorded preview examples
are labelled separately. Other researchers' files, prompts and credentials
are never needed to complete the form.
