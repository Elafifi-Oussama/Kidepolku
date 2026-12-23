# Local work checkpoint

- Done — V09a cbda445 and W01 implemented locally. The Chrome panel, local session, file gate, FirecREST client, review and watch flow are documented in [the workspace guide](extensions/kidepolku-workspace/README.md).
- Current — verified offline. No authenticated operations, submission or publishing. Seven request definitions matched both centres' public v1 OpenAPI documents (2.6.3).
- Tests — Python 63 focused, 639 full twice (62 upstream DCD warnings per run), 45 clean-install passes. Build, Ruff, formatting and strict mypy passed. W01 passed 25 Node tests and one offline browser integration test. JavaScript syntax, Prettier, sample dry-run equivalence and Slurm syntax passed.
- Blockers — Chromium policy refused unpacked loading. Chrome APIs and FirecREST transport were mocked. No live transfer or scheduler behaviour is claimed.
- Next — verify unpacked loading and local-only controls on an authorised Chrome desktop.
