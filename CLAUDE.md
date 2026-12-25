# Working on Kidepolku with Claude

Kidepolku gives researchers one simple language for several simulation engines.
Linux and HPC users write `.study` files. Studio offers the same tools on Windows.
Keep both routes simple, and deepen existing engines before adding new ones.

## Checks

```bash
ruff check . && ruff format --check .
mypy
python -m pytest -q
python developer/skills/verify.py
```

Run the checks before claiming success. Report skipped tests, engine versions
and anything not tested. Work on a branch. Push only when the owner asks.

## Rules that skills cannot override

1. Units stay attached until the engine boundary. Reject bad input before launch.
2. A result needs a value, an uncertainty or the reason it is withheld, a seed
   and the original engine files.
3. Compare engines with independent seeds. One run per engine proves nothing.
   Match cutoff, shift, ensemble and starting state first.
4. Never loosen a tolerance or change a pinned evidence hash to pass a test.
5. Versions in `pyproject.toml` win over versions in any skill. Install skill
   dependencies in a separate environment. The core has no required dependency.
6. Do not run MPI, GPU or Slurm jobs, or send files to outside services,
   without a request from the owner.

## Which skill to use

Skills marked `kidepolku-dev` come from the [reviewed bundle](developer/skills/CLAUDE_BUNDLE.md).
For project procedures, read `.agents/skills/<name>/SKILL.md` directly.

| Task | Project procedure | Claude skill |
| --- | --- | --- |
| Equations, units, tolerances | `kidepolku-numerical-accuracy` | `uncertainty-and-units`, `sympy` |
| Engine adapter or parser | `kidepolku-engine-development` | `architecture-patterns`, `molecular-dynamics` |
| Physical claim or engine comparison | `kidepolku-scientific-validation` | `statistical-analysis`, `scientific-critical-thinking` |
| Molecules, crystals and surfaces | `kidepolku-quantum-chemistry` | `rdkit`, `pymatgen` |
| Speed, memory, parallel work | `kidepolku-performance-optimization`, `kidepolku-hpc-benchmarking` | `python-performance-optimization`, `python-resource-management`, `get-available-resources` |
| Provenance and replicas | `kidepolku-reproducibility` | |
| Studio | `kidepolku-studio-development` | `frontend-design`, `webapp-testing`, `scientific-visualization` |
| Public Python interface | | `python-project-structure`, `architecture-decision-records` |
| Tests | | `python-testing-patterns` |
| CI and Windows packaging | | `github-actions-templates`, `python-packaging` |

Superpowers controls the process: brainstorm, plan, test first, debug, verify.
Use one process at a time. Choose `/feature-dev` only when the owner asks for it.
Before a merge, run `/pr-review-toolkit:review-pr` and read
`.agents/skills/kp-evidence-check/SKILL.md`. Ask `code-simplifier` for suggestions
only. Its built-in style rules are written for JavaScript.
