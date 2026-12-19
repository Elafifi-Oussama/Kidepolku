# Five-minute live demo | From a periodic overlap to a traceable result

Use for a separate presentation or after scoring a session. Showing it beforehand changes the first-use test. Rehearse in a clean source copy with the [quick-start](../RESEARCHER_QUICKSTART.md) environments. Use an empty output name. Keep the [reference report](../LAMMPS_VERIFICATION.md) open in case the machine cannot run LAMMPS. The schedule below is a speaking budget.

## 0:00–0:45 | A mistake that looks harmless

“Two particles lie at 0.01 and 2.19 nm in a periodic box of side 2.2 nm. What distance matters for their interaction?”

```bash
python examples/validation/case_02.py
```

Show the measured 0.02 nm separation and 0.05 nm screen. The error stops this exercise intentionally. “The nearest image crosses the boundary. I should check placement before spending compute time.”

## 0:45–1:35 | What we can check

Open `argon_simulation` in `examples/lennard_jones_lammps.py`. Point to the 216 sites, 6 × 6 × 6 grid, mass, box, 85 K, 2 fs and seed. “The model is a single species with a shifted Lennard-Jones potential. A passing setup check cannot demonstrate physical equilibrium.”

## 1:35–2:30 | Run locally

```bash
python examples/lennard_jones_lammps.py --executable .engine/bin/lmp --vectors --output argon-run
```

While it runs, open `argon-run/in.lammps`. Point to `units real` and `fix integrate`. If unavailable, run the dry command below, show the mode and label any reference numbers as coming from the previously recorded example.

```bash
python examples/lennard_jones_lammps.py --dry-run --output argon-plan
```

## 2:30–3:25 | Interpret the output

Read the actual temperature and pressure with their units. “We excluded the first fifth by step number. The remaining 1,600 regular observations form 16 blocks. The uncertainty is a block standard error estimate. I still need to investigate correlations and try independent seeds.” If only a dry run exists, open the reference study and distinguish it from the current input plan.

## 3:25–4:20 | Follow the evidence

Open `argon-run/draft.md`. Trace C2 to R2. In `study.json`, show `research.claims`, `research.draft_sha256`, `seed`, `engine_version` and the digest of `trajectory.dump`. “This lets us compare the draft with the recorded files. A hash cannot tell us whether the model was appropriate.” If the live run failed, use the reference report and explain which files a successful run would create.

## 4:20–5:00 | Close and take questions

“Which part of your current process would you keep? Where did this example fall short?” Choose one answer below if time permits.

- **Is this just a Python library?** Yes. Version 0.2.0 uses ordinary Python with unit-aware objects, runtime checks and a research record. There is no compiler or separate language to install.
- **Why not use ASE/OpenMM directly?** You may prefer those tools for their existing structure and simulation capabilities. Kidepolku tests whether connecting setup diagnostics to recorded evidence saves effort. Today its only execution adapter is local LAMMPS.
- **Can it run on CSC?** We have not tested it on CSC or Puhti. Slurm output is a print-only template with a placeholder account. No job is submitted. Site configuration and a controlled verification run would be needed.

In one local rehearsal the overlap exercise took 0.330 s, the vector-enabled argon command 4.998 s and the dry command 0.457 s. These measurements exclude installation, explanations and file navigation. See the quick-start for the environment.
