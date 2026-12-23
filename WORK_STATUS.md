# Roadmap checkpoint · V16a

- Done — Guard native GROMACS continuation with frozen NVE inputs and verified checkpoint copies
- Current — verified locally. Full Python 694 passed, focused 8, installed wheel 8. Ruff, formatting, strict mypy, build and clean core import passed.
- Next — V16b
- Blockers — no independent trials, live HPC or authenticated extension verification. Managed Chromium refused unpacked loading. W01 passed 26 offline checks.
- Exact HEAD entering this checkpoint — `ca3cd9a4c7786ba781f3e4cfe29922f893fa22aa`. Resolve the resulting commit with `git log -1 --format=%H -- WORK_STATUS.md`. The commit cannot embed its own hash.
