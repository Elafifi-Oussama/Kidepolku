# Claude skill bundle · 25 December 2026

The `kidepolku-dev` plugin packages 18 reviewed third-party skills. It holds no hooks, agents or connectors. The files are kept out of this repository. The bundle includes `SOURCES.json` with the hash of every file.

[CLAUDE.md](../../CLAUDE.md) says when to use each one. The Codex skills in `.agents/skills` and their lock are unchanged.

| Skill | Source | Commit | Licence | Local change |
| --- | --- | --- | --- | --- |
| `architecture-decision-records` | [wshobson/agents](https://github.com/wshobson/agents/tree/a9ef5575c0232ded3cc5fcdce09bc4cef249d1b5/plugins/documentation-generation/skills/architecture-decision-records) | `a9ef557` | MIT | None |
| `architecture-patterns` | [wshobson/agents](https://github.com/wshobson/agents/tree/a9ef5575c0232ded3cc5fcdce09bc4cef249d1b5/plugins/backend-development/skills/architecture-patterns) | `a9ef557` | MIT | None |
| `get-available-resources` | [K-Dense-AI/scientific-agent-skills](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/get-available-resources) | `e4e38c1` | MIT | Removed instruction to cite the skill library in user manuscripts |
| `github-actions-templates` | [wshobson/agents](https://github.com/wshobson/agents/tree/a9ef5575c0232ded3cc5fcdce09bc4cef249d1b5/plugins/cicd-automation/skills/github-actions-templates) | `a9ef557` | MIT | None |
| `molecular-dynamics` | [K-Dense-AI/scientific-agent-skills](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/molecular-dynamics) | `e4e38c1` | MIT | None |
| `pymatgen` | [K-Dense-AI/scientific-agent-skills](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/pymatgen) | `e4e38c1` | MIT | Removed allowed-tools pre-approval; Removed instruction to cite the skill library in user manuscripts |
| `python-packaging` | [wshobson/agents](https://github.com/wshobson/agents/tree/a9ef5575c0232ded3cc5fcdce09bc4cef249d1b5/plugins/python-development/skills/python-packaging) | `a9ef557` | MIT | None |
| `python-performance-optimization` | [wshobson/agents](https://github.com/wshobson/agents/tree/a9ef5575c0232ded3cc5fcdce09bc4cef249d1b5/plugins/python-development/skills/python-performance-optimization) | `a9ef557` | MIT | None |
| `python-project-structure` | [wshobson/agents](https://github.com/wshobson/agents/tree/a9ef5575c0232ded3cc5fcdce09bc4cef249d1b5/plugins/python-development/skills/python-project-structure) | `a9ef557` | MIT | None |
| `python-resource-management` | [wshobson/agents](https://github.com/wshobson/agents/tree/a9ef5575c0232ded3cc5fcdce09bc4cef249d1b5/plugins/python-development/skills/python-resource-management) | `a9ef557` | MIT | None |
| `python-testing-patterns` | [wshobson/agents](https://github.com/wshobson/agents/tree/a9ef5575c0232ded3cc5fcdce09bc4cef249d1b5/plugins/python-development/skills/python-testing-patterns) | `a9ef557` | MIT | None |
| `rdkit` | [K-Dense-AI/scientific-agent-skills](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/rdkit) | `e4e38c1` | MIT | Removed allowed-tools pre-approval; Removed instruction to cite the skill library in user manuscripts |
| `scientific-critical-thinking` | [K-Dense-AI/scientific-agent-skills](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/scientific-critical-thinking) | `e4e38c1` | MIT | Removed allowed-tools pre-approval; Removed instruction to cite the skill library in user manuscripts; Removed optional diagram step that sent text to OpenRouter |
| `scientific-visualization` | [K-Dense-AI/scientific-agent-skills](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/scientific-visualization) | `e4e38c1` | MIT | Removed allowed-tools pre-approval; Removed instruction to cite the skill library in user manuscripts |
| `statistical-analysis` | [K-Dense-AI/scientific-agent-skills](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/statistical-analysis) | `e4e38c1` | MIT | Removed instruction to cite the skill library in user manuscripts |
| `sympy` | [K-Dense-AI/scientific-agent-skills](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/sympy) | `e4e38c1` | MIT | Removed allowed-tools pre-approval; Removed instruction to cite the skill library in user manuscripts |
| `uncertainty-and-units` | [K-Dense-AI/scientific-agent-skills](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/uncertainty-and-units) | `e4e38c1` | MIT | Removed allowed-tools pre-approval; Removed instruction to cite the skill library in user manuscripts |
| `webapp-testing` | [anthropics/skills](https://github.com/anthropics/skills/tree/719bc4d770751e89b8937629f83a2f87bcdef070/skills/webapp-testing) | `719bc4d` | Apache-2.0 | None |

## Review scope

The instructions were scanned for hidden characters, links, network calls, process launches, credentials and deletions. Main instructions were read in full or in part. All 29 bundled command-line tools started with `--help`. This is not a complete security audit or a scientific validation.

`pymatgen` can query Materials Project with a key. Everything else works offline after installation.

## Updating

Compare the new upstream commit with the pinned one, repeat the review, then rebuild the bundle. Never load an unreviewed branch.
