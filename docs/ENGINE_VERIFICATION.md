# Engine verification log

## Stage 0 · 2026-12-20 UTC

The clean starting revision was `bac85f6b58a4abbd6a0548244e8997d14dc8fc6f`.
No source, examples or tests were changed in this checkpoint.

- CPython 3.12.14 and local LAMMPS 22 Jul 2025 Update 4 ran all 267 tests.
- Ruff lint and formatting, strict mypy and the isolated wheel and source build passed.
- A fresh virtual environment installed the wheel offline without dependencies.
  The water check, dry and real 20,000-step argon examples and both language
  guides passed there. The native argon inputs matched. Public records came
  from the verified 3A cache with network downloads disabled.
- A scan of 3A changes found one synthetic accession flagged as a potential
  secret. Manual review found no credentials or private paths.

See the [3A verification procedure](MILESTONE_3A_VERIFICATION.md) for reproduction.
