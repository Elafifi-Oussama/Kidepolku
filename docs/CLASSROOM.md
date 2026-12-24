# Classroom

Use **Classroom** in [Studio](STUDIO.md) for a small lab where each learner
works through a different numerical case and explains the science. A teacher
can try both roles on the same computer. The four core exercises run in the browser
without an engine or database connection. They use a fixed structure,
previously calculated spectra and two mathematical examples. An optional
extension lets learners repeat the water calculations in installed Studio.

## Run a first lab

1. **Create**. Choose a subject and one of its settings. Set the class size
   from 1 to 30. Switch the preview number to check the cases. Adapt the
   written question to your course. The two calculations and the choice of
   interpretation follow the selected template.
2. Select **Create assignment** and then **Download assignment**. Keep the
   original `class-….json`. Give the class the same file and assign each
   learner a different number. Use **Try as student** to preview the full
   task yourself. Never share the private Studio session URL.
3. **Solve**. On their own device each learner selects **Open assignment**,
   chooses **Your variant**, reads the data, enters two values in the stated
   units, selects an interpretation and explains their reasoning. **Download
   response** produces `response-…-number.json`. Send that file through the
   agreed course channel. Changing variants clears the current answers after
   confirmation.
4. **Review**. After a reload choose **Open original class**. Select **Import
   responses** to read one or several files. Choose a variant for the reference
   calculations, written answer and discussion guide. Read the reasoning
   yourself. If you changed the question, adapt the subject guide accordingly.
   Write **Instructor feedback**, then **Export feedback** for each learner.
   The HTML file opens locally for printing and contains the worked answers.
   Share each report privately after the exercise.

Save files before reloading or leaving the page. Unexported work and notes
live in this tab only. To reconsider a revised response, export current
feedback, reload and import the desired set of files with the original class.

## Pause and return

- **Solve → Save draft** downloads a private `draft-….json` with the
  assignment, variant, partial answers, interpretation, explanation and
  optional declarations. **Solve → Open draft** restores these fields.
  Use **Download response** to submit completed work. The draft itself
  cannot count as a submission.
- After importing responses, use **Review → Save review** to download a
  `private-review-….json`. Keep it in approved private storage. This
  unencrypted file contains all received responses, declarations, instructor
  comments, the assignment and the selected variant. **Review → Open review**
  validates the entire file before replacing a class. It recomputes all
  objective checks. Keep the original responses too. A review file can
  be edited by its holder and has no authentication.
- Save again after changes. There is no autosave or online synchronization.
  The private review file allows up to 1 MiB. Drafts and individual
  submissions allow 16 KiB each. Share the assignment with the group and
  only the individual feedback file with each learner.

## What the learner investigates

| Subject | Instructor setting | First variant at the default setting |
| --- | --- | --- |
| Protein structure | Cα threshold of 0.8, 0.6 or 1.0 nm | MET1 to GLU16 measures 0.55057 nm. Sequence separation is 15. |
| Quantum chemistry | Water RHF, STO-3G to 6-31G or the reverse | The lowest line moves by −433.039 cm⁻¹. One three-atom geometry requires 18 displaced gradients. |
| Molecular dynamics | Timestep of 2, 1 or 0.5 fs | The continuous displacement is +0.480 nm over 0.400 ps. |
| Liquid physics | Energy cutoff at 2.5, 2.0 or 3.0 σ | At 0.3405 nm the shifted pair energy is +0.01625 kJ/mol. The radial force is repulsive. |

Each setting offers 30 numerical cases. Repeating the same setting and
variant repeats the case, even if a new assignment ID is issued. These
are practice variants of four exercises. No claim of equal difficulty
or suitability as a secure exam is implied.

### Protein structure

Rotate the trace and use the printed 3D coordinates. The diagram is a
projection. Divide the Euclidean separation in Å by 10 to obtain nm.
A distance strictly below the assigned threshold counts as a contact in
this exercise. Compute sequence separation as the absolute difference
between residue numbers. Ask what trajectory, sampling and uncertainty
would be needed to estimate contact frequency in solution. A single
structure cannot establish a lasting bond or persistence in solution.

The embedded names and positions correspond to the 76 Cα records of
chain A in [ubiquitin 1UBQ](https://www.rcsb.org/structure/1UBQ),
S. Vijay-Kumar, C. E. Bugg and W. J. Cook,
[entry DOI](https://doi.org/10.2210/pdb1UBQ/pdb),
[wwPDB CC0 terms](https://www.wwpdb.org/about/usage-policies).
The [PDB file](https://files.rcsb.org/download/1UBQ.pdb) used for the
extract had SHA-256
`d4a6812d8951cf6594e6a0763f089e35f5a80b62acb3c117b2c5565228a7b161`.
Positions 73–76 have reduced occupancy and appear for context only.
The pairs are at least five residues apart and their distances differ
from the chosen threshold by more than 0.015 nm to avoid rounding ties.

### Quantum chemistry

Use the [recorded PySCF water calculations](VIBRATIONS.md) for the named
water geometry. Subtract the first wavenumber from the second at the same
rank after reoptimization. Changes in geometry and basis can both affect
this comparison. Rank alone cannot establish mode identity. For the
assigned 1–10 geometries, count two displaced gradients per Cartesian
coordinate per atom. This excludes optimization and other checks.

### Optional live water lab

On a supported Linux installation with Python 3.11 or 3.12, run these
commands from the project checkout in a virtual environment.

```bash
python -m pip install ".[rdkit,pyscf,vibrations]"
kidepolku studio --offline --output studies
```

1. **Classroom → Create → Quantum chemistry → Create assignment → Try as student**.
   A learner with an assignment can instead open it via **Solve**.
2. Select **Review STO-3G** or **Review 6-31G**. Inspect the fixed
   [water template](../src/kidepolku/_geometries.py), Python request and
   gradient input. Only the basis name goes to the local review endpoint.
   No answers, variant numbers, prompts or declarations accompany the run.
3. **Run calculation** explicitly starts one neutral singlet PySCF RHF
   optimization followed by 18 displaced gradients, even when the exercise
   asks for a hypothetical workload of several geometries. Use **Back to
   Classroom** and review the other basis separately. Missing dependencies
   block the run. No other provider is substituted.
4. Compare the three unscaled harmonic wavenumbers in each result to the
   printed values. The difference is computed minus printed, in cm⁻¹.
   Use the printed values for the three objective checks so the exercise
   still works offline. Any live result and its evidence remain in Studio
   [Results](STUDIO.md#reopen-local-results). The portable HTML has no
   engine connection. A saved class file cannot start a job.

| PySCF RHF basis | Local check on the fixed template, cm⁻¹ |
| --- | --- |
| STO-3G | 2170.045721, 4140.006203, 4391.069494 |
| 6-31G | 1737.006824, 3988.500309, 4145.431534 |

These Linux checks used the idealized starting coordinates of
`Substance("water")`, with each geometry optimized independently. The
largest absolute difference from the rounded teaching values was below
0.0005 cm⁻¹. Regression tests allow 0.005 cm⁻¹ for numerical variation.
Agreement with the recorded calculation does not establish agreement with
experiment. The PubChem example has a different starting conformer.

### Molecular dynamics

Follow a constructed five-sample x path through a fixed 4 nm box. Toggle
between wrapped and continuous positions. With the provided signed image
flags, use `x + 4 nm × image` at each endpoint. Multiply the step difference
by the timestep and divide fs by 1,000 for ps. A half-box jump without
image history needs more information.

### Liquid physics

Use the rounded [argon parameters](PRESETS.md) σ = 0.3405 nm and
ε = 0.996 kJ/mol. With x = r/σ, evaluate U(x) = 4ε(x⁻¹² − x⁻⁶) and
subtract U(rc/σ). Every assigned distance lies inside the cutoff. The
force is −dU/dr. An energy offset leaves the force unchanged there.
The force reverses at 2^(1/6) σ. This classical pair exercise gives
no bulk pressure or viscosity.

## Checks and privacy

- The original assignment fixes the ID, subject, setting, class size and
  written question. Import checks those fields and the file version, then
  recomputes all three checks locally. A repeated variant or invalid file
  rejects the entire incoming batch and preserves earlier responses. For response imports use UTF-8 JSON,
  at most 30 files per batch and 16,384 bytes per file.
- Counts must match exactly. Other answers allow an absolute error of
  0.0005 in the displayed unit, with a small floating-point allowance.
  Round at the end. The interpretation supplies the third check. The
  explanation is required and reviewed by the instructor. A count of
  correct answers cannot establish understanding on its own.
- Use variant numbers. Keep names and private research data out of prompts,
  responses and feedback. Users transfer files themselves. Treat the files
  as course records. There is no roster, authentication, synchronization
  or automatic submission. A matching file cannot prove identity or
  independent work. The calculation logic is publicly readable.
- The [optional disclosure](LEARN.md) records four self-reported steps.
  The response file includes the choices. A percentage appears only when
  all four are declared. It describes the share of tasks reporting help,
  never the fraction of content generated by AI. It has no effect on the
  checks. The printable report omits the disclosure. Classroom cannot
  detect undeclared assistance.
