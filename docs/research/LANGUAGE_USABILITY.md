# Can researchers write a trustworthy first simulation?

**Decision for 3A.** Keep Kidepolku as an embedded language in ordinary Python. A researcher should be able to describe a system, inspect the assumptions and change one parameter without learning a second grammar. Test whether they can also explain what ran and what the result means.

All external sources linked here were consulted **2026-12-19**. This is a targeted review of studies, technical reports and official examples. The recommendations and time targets below are design decisions. There are no Kidepolku participant results in this review.

## Evidence and limits

| Source and observation | Consequence for Kidepolku | Limit |
| --- | --- | --- |
| [Alnæs et al., Unified Form Language](https://arxiv.org/pdf/1211.4047) use Python syntax to construct mathematical expressions that other software can process. | Let Python handle names, composition and control flow. Keep the physics in checked objects that can be inspected before execution. | A finite-element language demonstrates feasibility. It does not measure MD usability or justify building a compiler. |
| [Robillard and DeLine, API learning obstacles](https://link.springer.com/article/10.1007/s10664-010-9150-8) identify intent, examples, mapping to scenarios, access to deeper details and presentation as documentation concerns. | Start with a research task. Show the expected output and how to inspect a default immediately beside the call. | Published abstract of a study of professional developers at Microsoft. Transfer to researchers needs testing. |
| [Carver et al., research software survey](https://pmc.ncbi.nlm.nih.gov/articles/PMC9138129/) report a need for training time and opportunities among 1,149 respondents, mostly in the US. | Use the same names in notebooks, scripts, errors and guides. Count help requests and recovery time. | Self-report across domains cannot predict the adoption rate in a simulation group. |
| [Mangul et al., installation tests](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.3000333) found 57.1% of 98 sampled omics tools failed their strict instructions-only installation test. Manual intervention rescued some. | Run examples from a clean wheel installation. Time setup separately from writing the simulation. Offer a check that works before LAMMPS is installed. | This measures historical installability under a particular protocol. It gives no success rate for our 15-minute coding task. |
| [List et al., usable computational biology software](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1005265) recommend standard formats, a small required parameter set, early feedback and logs. [Wilson et al.](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1005510) recommend a small test dataset and recording how data were obtained. | Pair a short preset call with its parameter values, origin, overrides and a repeatable small example. | These are practitioner recommendations. A preset still needs scientific review for each intended use. |

## Eight interfaces worth comparing

The first column links to the documented feature. The last two columns describe our choices, including failure modes to avoid when borrowing an idea.

| Interface | Adopt | Avoid in Kidepolku |
| --- | --- | --- |
| [ASE calculators](https://docs.ase-lib.org/ase/calculators/calculators.html) | Keep geometry distinct from the calculator supplying energy and forces. | A geometry inspection that silently requires engine installation or starts a calculation. |
| [OpenMM application layer](https://docs.openmm.org/latest/userguide/application/02_running_sims.html) | Compose a model and an integrator with quantities. Make stepping deliberate. | A first example that requires understanding every platform and force-field option. |
| [MDAnalysis quick start](https://userguide.mdanalysis.org/stable/examples/quickstart.html) | Give atoms and frames explicit identities. Show iteration over changing coordinates. | Depending on a hidden current frame or treating guessed masses as measured inputs. |
| [Biopython SeqIO](https://biopython.org/docs/latest/Tutorial/chapter_seqio.html) | Distinguish reading one record from iterating many. Check the expected cardinality. | Silently taking the first ambiguous database match. |
| [RDKit molecule readers](https://www.rdkit.org/docs/GettingStartedInPython.html) | Provide named constructors for specific representations and expose failed parsing. | Letting a failed read surface much later as an attribute error on `None`. |
| [signac tutorial](https://signac.readthedocs.io/en/latest/tutorial.html) | Identify each run by its inputs, including replica and seed, and separate its outputs. | Encoding essential scientific settings only in folder names. |
| [AiiDA code configuration](https://aiida.readthedocs.io/projects/aiida-core/en/stable/howto/run_codes.html) | Separate reproducibility metadata from private connection details and link code to calculations. | Requiring a database or daemon to inspect one local system. |
| [Pint tutorial](https://pint.readthedocs.io/en/stable/getting/tutorial.html) | Attach units to quantities, provide explicit conversion and reject incompatible dimensions. | Inferring a missing unit from a magnitude or silently converting per-mole energies into per-particle values. |

## Ten binding rules for public API review

1. **Use ordinary Python.** A minimal script must run with the supported interpreter and the same imports as a notebook.
2. **Name the scientific choice.** Use named arguments for easily confused inputs. Make a random seed explicit in every simulation example.
3. **Keep physical units visible.** Require units on dimensional inputs, document dimensionless values and test conversions at every engine boundary.
4. **Expose defaults.** A preset must reveal its form, source, version, units, limitations and effective overrides. Keep the manual constructor available.
5. **Validate before execution.** Check dimensions and invalid values early. Collect setup findings before launching a process. Identify what the checks cannot establish.
6. **Make errors repairable.** Say what failed, what was expected and how to correct it. An unknown substance should list supported names. Test the corrective path.
7. **Separate planning from measurement.** A dry run yields inspectable inputs. Require an explicit execution request for measured observables. Keep credentials out of exports.
8. **Preserve uncertainty and identity.** Distinguish missing data from zero. Give results a unit and a justified uncertainty or explain its absence. Link claims to registered evidence.
9. **Keep integrations optional.** A clean core install must run offline checks without a cluster, engine or chemistry stack. Preserve the supported native files for independent review.
10. **Test the teaching path.** Run each available example from a fresh environment. Give the same scientific checks in both language guides. Label unimplemented calls as planned and keep them outside runnable blocks.

## Adoption questions to test

| Decision a researcher makes | Observable evidence to collect |
| --- | --- |
| Can I learn and recover independently? | Time installation, first check, first real output and repair of a unit error separately. Note the exact term or diagnostic that caused a stall. |
| Can I keep my existing workflow and trust the result? | Have an engine user inspect the native inputs, compare one raw row with a converted quantity and find a preset override in provenance. Record discrepancies. |
| Will it fit the lab's machines and time budget? | Measure setup, integration, parsing time and peak memory separately against the same direct LAMMPS run. Ask an HPC user what would fail without network access or with site modules. No scalability claim follows from 216 atoms. See the [CSC job requirements](https://docs.csc.fi/supercomputing/running/creating-job-scripts-roihu/). |
| Can my group support and reuse it? | Ask where they would report a minimal failing example, who would maintain an adapter and whether their institution permits reuse. Check for actual repeat use after 14 days. The [FAIR4RS principles](https://pmc.ncbi.nlm.nih.gov/articles/PMC9562067/) call for a clear licence and detailed provenance. Kidepolku’s own code uses [Apache-2.0](../../LICENSE). See [third-party terms](../../NOTICE). [Public visibility alone](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/customizing-your-repository/licensing-a-repository) does not grant general reuse rights. |

## Teaching sequence

Use [Diátaxis](https://diataxis.fr/) to separate learning, practical instructions, reference and explanation. Lead with the [English](../LANGUAGE_GUIDE.md) or [Arabic](../LANGUAGE_GUIDE_AR.md) guide. Aim for one successful check within five minutes on an installed system. Teach one change per example, then let readers inspect the result before moving on.

For future documentation, build a task-based cookbook like the [RDKit Cookbook](https://www.rdkit.org/docs/Cookbook.html), starting with changing a cutoff and reopening a trajectory. Put units, defaults, supported formats and exceptions in a searchable API reference. Index common mistakes by the actual message, with a failing line and its repair. A future Jupyter notebook should reproduce the same tiny script after a kernel restart and **Run All**, with no hidden files or live network requirement. See [Rule et al. on notebooks](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1007007).

## Acceptance test for the language

**Question.** Can a Python researcher new to Kidepolku author and interpret a correct first local run in **under 900 seconds**, using only the short guide?

- **Setup.** Use a fixed source revision and a prechecked local CPU, Python environment and LAMMPS executable. Record installation failures and times separately. Give each newcomer a blank file, their choice of guide and the task below. Permit editing, ordinary interpreter feedback and the guide. Record any reference lookup, complete example copied, external help or hint as assisted.
- **Task.** Write a checked 216-site argon NVT study in a 2.2 nm cubic box on a 6 × 6 × 6 grid. Use the argon preset, 85 K, 2 fs and 20,000 steps. Assign a seed different from the one in the guide. Explain the preset source and the effect of changing one parameter. Run locally, then show a temperature estimate and the raw data behind it.
- **Clock.** Start when the task and guide are revealed. Include reading, editing, errors and local execution. Stop only when the evidence is shown and interpreted. An early dry run is a useful milestone. It cannot satisfy the measurement criterion.
- **Score.** Verify mass and charge, placement, units, controls, seed, preset, checks and final step against the script and run record. Require a temperature in K, an explanation of the block standard error, and recognition that successful checks do not prove equilibration. Pass an individual only if all items are correct, unassisted and strictly below 900 seconds. Record timeouts, incorrect answers and assistance separately.
- **Report.** Give the count passing over everyone assigned, median time among completions, assistance and recurring problems by guide and experience. A fast incorrect run fails. Test a revised guide with new participants. This is a proposed additional task. Keep its scores separate from the [frozen 2B criteria](../validation/RESULTS_TEMPLATE.md), which time a different sequence including water and installation.
