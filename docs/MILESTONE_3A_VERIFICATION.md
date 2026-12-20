# Milestone 3A verification

Local checks on 2026-12-20 UTC, version `0.3.0.dev0`. The baseline at `9517a07` passed 148 tests. All original tests and examples are unchanged. The new tests cover the argon preset, both guides, the four public data sources and shared cache handling.

## Test and build

Run in a development environment from the repository root. The optional executable `lmp` enables the local integration tests. Provider tests use synthetic responses or mocks and need no public network access.

```bash
python -m pip install -e '.[dev]'
python -m pytest -q
ruff check .
ruff format --check .
mypy
python -m mypy docs/validation/summarize.py
python -m build
```

| Check | Observed result |
| --- | --- |
| CPython 3.12.14 with LAMMPS 22 Jul 2025 Update 4 | 267 passed, including 119 new cases |
| Same tests without `lmp` on PATH | 255 passed, 12 optional execution tests skipped |
| Ruff, formatting and strict mypy | Passed, including a separate type check of the validation summarizer |
| Build and installation | Source archive and wheel built. A fresh CPython 3.11.18 environment installed the wheel without dependencies. `pip check` passed and the CLI reported `0.3.0.dev0`. |
| Staged files | `detect-secrets` flagged one synthetic UniProt test accession. Manual review found no credentials or private participant or project data. No provider responses or local run directories are included. |

## Exercise the installed wheel

On Linux with Python 3.11 and `lmp` on PATH, use a fresh directory. The extracted archive supplies examples and documentation. The import comes from the installed wheel.

```bash
check_dir=$(mktemp -d)
python3.11 -m venv "$check_dir/venv"
source "$check_dir/venv/bin/activate"
python -m pip install --no-index --no-deps dist/kidepolku-0.3.0.dev0-py3-none-any.whl
python -m pip check
kidepolku --version
tar -xzf dist/kidepolku-0.3.0.dev0.tar.gz -C "$check_dir"
cd "$check_dir/kidepolku-0.3.0.dev0"
export OMP_NUM_THREADS=1 XDG_CACHE_HOME="$check_dir/cache"
python examples/water_check.py
python examples/lennard_jones_lammps.py --dry-run --output argon-plan
python examples/lennard_jones_lammps.py --steps 20000 --output argon-run
cmp argon-plan/in.lammps argon-run/in.lammps
cmp argon-plan/system.data argon-run/system.data
```

- Water inspection reported 1,000 molecules, 3,000 atoms and net charge 0 e. No water dynamics ran.
- The dry run and real argon run produced identical input and data files. The 216-site NVT run (85 K target, 2 fs, seed 42) produced 2,001 thermodynamic rows and 41 frames.
- Discarding through step 4,000 left 1,600 samples in 16 blocks of 100. The observed mean and block standard error were 84.802 ± 0.255 K, 72.88 ± 10.61 bar and −841.50 ± 1.17 kJ/mol of simulation cells for temperature, pressure and total energy. Block independence and equilibration remain unverified. These numbers describe one run, not acceptance thresholds.

## Guides and optional live checks

Run the six Python blocks in each guide in order in its own session. Call `measure()` for local LAMMPS. Both the [English](LANGUAGE_GUIDE.md) and [Arabic](LANGUAGE_GUIDE_AR.md) examples produced a study linking claim C1 to result R1 and recording the argon preset. The [preset examples](PRESETS.md) also passed. No researcher timing trial was conducted.

For the optional network check, call `inspect_records()` once, then `inspect_records(offline=True)` with the same cache. Both guides and the available [roadmap example](research/INTEGRATION_ROADMAP.md) read the saved records with downloads disabled. Recomputing SHA-256 matched the stored digests of all five responses. The four providers can change their records after this snapshot.

| Record | Observed result | Interpretation limit |
| --- | --- | --- |
| RCSB 1UBQ, PDB revision 6 | Chain A, 1.8 Å, no recognized missing-residue rows | Completeness unknown |
| AlphaFold DB P0CG48, model v6 | Metadata and model retrieved. Mean Cα pLDDT 88.645 over 685 residues | Local confidence varies along the sequence |
| UniProtKB P0CG48, release 2026_04 | Polyubiquitin-C, 685 residues | Different from a single 76-residue 1UBQ chain |
| PubChem caffeine, release unavailable | CID 2519, C8H10N4O2, formal charge 0 e, 3D conformer reported | No coordinates or partial charges obtained |

These are inspection results. Structure preparation, parameter assignment and scientific validation require separate work.
