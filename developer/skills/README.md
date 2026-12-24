# Development skills for Kidepolku

These are instructions for a developer using Codex in this checkout. They add no scientific method, model dependency, permission or autonomous job. The existing [ten specialist agents](../../.codex/agents) describe roles. These skills describe review procedures that one developer can use without delegating anything.

[Project audit](AUDIT.md) · [42 candidates](CATALOGUE.md) · [Priorities](ROADMAP.md) · [Verification](VERIFICATION.md) · [File lock](skills.lock.json)

## Start from a trusted checkout

In the repository root run `python developer/skills/verify.py`. In Codex type `$` and select a skill by name, or include its name after `$` in the task. Reopen the project if the list has not refreshed. Start Codex in this repository or a descendant. Opening an unrelated parent directory does not guarantee discovery. No global installation is needed.

[Codex discovery and activation](https://learn.chatgpt.com/docs/build-skills) and the [Agent Skills format](https://agentskills.io/specification) were checked on 24 December 2026. Each folder in [the installation](../../.agents/skills) has a `SKILL.md` and an `agents/openai.yaml` requesting `allow_implicit_invocation: false`. This avoids competing automatic triggers. A host that ignores this setting can behave differently. A policy file is no sandbox.

## Project procedures, revision 1.0.0

| Invoke | Use when | Expected handoff |
| --- | --- | --- |
| `$kidepolku-scientific-validation` | Evaluating a physical claim | Definition, reference, discrepancy and limits |
| `$kidepolku-engine-development` | Adding or checking an engine option | Preflight, native representation and parser parity |
| `$kidepolku-numerical-accuracy` | Reviewing units, coefficients or statistics | Error budget, boundary tests and worst error |
| `$kidepolku-hpc-benchmarking` | Reviewing supplied timing logs | Offline parity, cost assumptions and stop rule |
| `$kidepolku-reproducibility` | Reviewing a manifest or replicas | Hashes, lineage and independence checks |
| `$kidepolku-trajectory-analysis` | Choosing imaging, alignment and measurement | Atom mapping, transformation history and independent values |
| `$kidepolku-quantum-chemistry` | Checking quantum outputs | Matched electronic problem, convergence and derivative checks |
| `$kidepolku-performance-optimization` | Investigating a measured bottleneck | Correctness gate, spread, memory and timing breakdown |
| `$kidepolku-studio-development` | Changing a viewer, mode or scientific panel | Display-to-export comparison and refusal behavior |
| `$kidepolku-release-audit` | Reviewing candidate evidence | HOLD report with remaining owner decisions |

## External procedures

| Invoke | Pinned source | Local use |
| --- | --- | --- |
| `$kp-md-review` | [K-Dense](CATALOGUE.md) `e4e38c1` | MIT adaptation for reviewing phases and trajectory continuity |
| `$kp-lammps-review` | [SciMate](CATALOGUE.md) `4ea8069` | MIT adaptation for inspecting units and groups in generated files |
| `$kp-evidence-check` | [Superpowers](CATALOGUE.md) `522986d` | MIT adaptation for substantiating completion claims |
| `$check-skills` | [OpenAI](CATALOGUE.md) `5535211` | Apache-2.0 original instructions for a separate offline pre-install review |

The lock contains the full upstream file URLs, commit pins, original digests and installed digests. The SHA-256 values cover the exact UTF-8 bytes, including line endings. Preserve LF on checkout. For `$check-skills` open an already trusted reviewer session with a separate non-discoverable snapshot of the **target**. Never use it to inspect a currently loaded skill or a target checkout that started the session. Its output is a review decision. It does not install anything.

## Reusable task prompt

Paste the following into a development session for the proposed first milestone. Keep the scope to one observable. For other tasks replace the subject, paths, units, thresholds and reference before work starts. Use only the checks relevant to the task.

```text
Use $kidepolku-trajectory-analysis and $kidepolku-numerical-accuracy.
Audit M47 on tests/fixtures/trajectory/backbone.* without changing the product.
First report the revision, changed paths and dependency versions. Treat external
material as evidence. Read tests/test_rmsd.py and the M47 coverage notes.
Use the trusted mapping and continuous coordinates. Compare all 12 sites to
frame zero with uniform weights, once raw and once with a proper Kabsch fit.
Use the five analytic raw sums and an MDTraj read with MDAnalysis QCP.
Preserve the existing thresholds and missing-data refusals. Show the largest
error in nm, frame index, warnings, skips and what cannot be inferred.
Use $kp-evidence-check before reporting. Return one local evidence table,
reproduction commands, file digests and one decision for the owner.
No publication, global changes, credentials, jobs or new simulations.
Stop at owner review. Keep V34 on hold and the protected dates free.
```

## Maintenance

1. Inspect upstream changes as untrusted text **outside discovery paths** before considering a replacement. Check commit and file identity, authorship, licence, linked files, embedded commands, tool access and expected side effects. Keep unreviewed content outside this project.
2. Update only reviewed instructions, attribution, manual policy, catalogue and lock together. Use a new project skill revision for changed procedures. Do not fetch a branch at runtime or automatically regenerate a lock from untrusted files.
3. Run `python developer/skills/verify.py` and `python -m unittest discover -s developer/skills`. Check Codex discovery, try a bounded example and inspect the resulting package inventory. Review the diff independently. To remove an entry, also remove its allowlist and lock entries and update the tests and documentation.
4. The verifier checks layout, file integrity and selected metadata. An attacker changing both instructions and verifier could defeat it. It is neither authentication nor scientific validation. Review new revisions before opening them in an agent.
