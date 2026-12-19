# Post-task interview | 15 minutes

Ask the main questions in order. Use one probe only if needed. Let the participant disagree. Do not pitch a feature or list engine choices before their answer. Skip any question they decline. Keep a distinction between an observed action, something they recall and a prediction. Use the private [notes sheet](SESSION_NOTES.md).

### Minutes 0–3 | Current practice

“Think about the last simulation you helped prepare. Without naming the study or showing any data, walk me from receiving a structure to deciding you could start the run.”

- Which tools did you actually open?
- Where did you pause or ask someone else to check your work?

### Minutes 3–6 | Errors and consequences

“Tell me about a setup problem you found late, if one comes to mind. How did you first notice it?”

- Was the main cost debugging, queue time, compute time or something else? A rough range is enough.
- Point to one message today that changed your initial decision, or explain why none did. What action followed?

### Minutes 6–9 | Compute and scheduling

“If you use an HPC system, what did you have to change the last time you moved from a local check to a scheduled job?”

- What in a Slurm template would you want to inspect yourself?
- If you run locally, where do you see the biggest delay in preparing a new run instead?

### Minutes 9–12 | Reproducibility and trust

“Imagine a colleague needs to reproduce today's result next month. Which files would you give them, and what would still be missing?”

- Ask them to point to a relevant artifact from the task. Avoid asking for their own files.
- “What do you understand the reported uncertainty to cover? What would you check before citing the value?”

### Minutes 12–15 | Reuse decision

“Think of the next simulation task you expect to do. Which tool would you open first? Where, if anywhere, would Kidepolku fit?”

- “If you could change one thing that would affect that choice, what would it be? What could you do then that you cannot do today?”
- “What would make you decide against using it?” Record a concrete use case or a clear refusal. Do not press for a positive answer.

### Optional day-14 check

Send one message only to people who opted in. “Since the session, have you independently used Kidepolku with a second setup? Yes, no or prefer not to answer. If yes, which step did you complete? Please omit input files, results and identifying details.” Count a completed independent check or run on another setup, including a public one. Repeating the coached demo alone does not count. Keep nonresponse separate from no.
