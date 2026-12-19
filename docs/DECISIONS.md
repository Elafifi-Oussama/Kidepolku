# Decisions and trade-offs

## 1. Keep the researcher in Python

Use Python 3.11+ with composition and small structural protocols. A script and notebook share the same constructors. Ordinary Python makes adoption easier, but the CLI must execute trusted code. Static inference cannot cover arbitrary Python. Start by measuring where runtime feedback is too late. The 90/10 target requires evidence from new users.

The original prototype was unavailable. The [audit](AUDIT.md) distinguishes recovered behavior from verified source reuse. Diagnostics are in English like the package and docs. Stable rule codes allow a later Arabic message catalog without duplicating scientific logic.

## 2. Limit the dependency surface

There are zero runtime dependencies outside Python. A short scalar implementation keeps the initial install small on HPC and makes the unit rules inspectable. It supports finite numbers, integer powers, multiplicative units and decimal scales. There are no offsets, arbitrary physical constants, NumPy broadcasting or uncertainty propagation. Evaluate Pint or an existing engine's units before widening that scope. The small implementation still needs reference tests.

| Tool | Scope and reason |
| --- | --- |
| setuptools | PEP 517 build backend, source layout, package metadata and editable installs |
| pytest | Development only. Fixtures and parametrization cover rule matrices and CLI behavior |
| Ruff | Development only. One tool for formatting, imports, lint and public docstring checks |
| mypy | Development only. Strict Python type checking of package, examples and tests |
| build | Development only. Build a source distribution and then a wheel from it to expose packaging gaps |

Python itself supplies JSON, dataclasses, file hashes, CLI parsing, timestamps, arithmetic and neighbor binning. An external engine should be an optional extra with an isolated adapter.

## 3. Preserve physical distinctions

Dimensions track length, mass, time, temperature, amount of substance and elementary charge. `kJ / mol` and `g / mol` are compound units. A per-mole quantity cannot silently become a per-cell quantity. Converting between the two requires a stated physical convention. Quantities retain the chosen display unit for sums and differences. Unit conversion rescales the decimal representation before returning a float. Use tolerances for arithmetic with floats. Comparisons including equality reject incompatible quantities.

A bare number lacks physical context. A correct-looking but incorrectly labeled number may escape all dimensional checks. Mislabeling a length by a factor of ten changes a volume by a factor of a thousand. The demo asks users to inspect both length and number density. The package does not guess the intended phase or universal density bounds.

## 4. Separate the molecule template from placement

The initial sketch used `System([water] * 1000, box)`. This duplicates one position a thousand times. Preserving positions allows us to find bad imported coordinates. The example explicitly calls `.on_grid((10, 10, 10))` for predictable geometry. A grid with aligned molecular dipoles is a poor starting model for equilibrated bulk liquid. A later workflow needs a tested packing tool and relaxation.

Standard XYZ omits charges, bonds, cell and units. The reader assumes angstroms unless told otherwise, requires one frame and four fields per atom, checks symbol syntax and rejects nonfinite coordinates. It does not infer a periodic table identity or topology. One missing charge makes the total unknown. The example verifies atom order and declares partial charges explicitly. These values alone do not define a force field.

## 5. Treat warnings as prompts to investigate

| Rule | Current choice | Scientific limit |
| --- | --- | --- |
| Overlap | Error below 0.05 nm, configurable. Distances within a relative tolerance of 1e-12 of the cutoff count as equal | This is a geometric screen. Bond lengths, constraints, virtual sites and species need model-specific criteria |
| Net charge | Warn if unknown or absolute total exceeds 1e-6 e | Charged cells may be intentional. Review long-range electrostatics and neutralization |
| Timestep | Error if nonpositive. Warn above 1 fs if any H atom is present, otherwise above 2 fs | Frequencies, mass repartitioning, constraints and integrators decide stability. A short energy-drift test is still needed |
| NVT and NPT | Require positive absolute temperature and bath control. NPT also requires pressure control and a variable box | Bath objects declare intent only. Nonpositive pressure is flagged for review because negative pressure can be intentional |
| Seed | Warn when absent. Reject negative, non-integer or boolean seeds | The adapter must later validate engine-specific ranges and streams. A seed cannot guarantee identical parallel trajectories |

## 6. Keep simulation checks separate from execution

`Simulation.run(steps, backend)` preserves the calling convention but returns a `DryRun` in this milestone. Use `plan.script` in place of `trajectory.pressure.mean()`. Supplying a potential does not run its methods. The core cannot infer engine defaults, constraints or the cost of 100,000 steps. The Slurm template prints a fixed message only. Resource values mirror the requested example and carry no performance recommendation.

The account is always `project_XXXXXXX`. Nodes must be positive integers. Wall time accepts HH:MM:SS with two hour digits and a positive duration. Partition labels `small` and `large` are Puhti-style suggestions for one and multiple nodes. Site policy, module availability, CPU binding, memory, queue limits and account authorization must be rechecked against current CSC documentation before designing submission. `bash -n` checks shell syntax only. No cluster was contacted.

## 7. Make incomplete research visible

Use `Result(name, value, uncertainty, uncertainty_note)` and pass that object to `add_result` and `add_claim`. A raw quantity lacks a named estimator and uncertainty. Missing, negative or mismatched uncertainty blocks research export. Unexplained zero uncertainty raises a warning. The water example computes a deterministic input ratio, explicitly conditional on fixed N and V. Never report a zero standard error merely because a trajectory is unavailable.

Claim links use object identity. Two measurements with equal values can come from independent calculations. A single simulation cannot establish a temperature trend. Use multiple independent conditions, equilibration checks, uncertainty estimates that address time correlation and a justified comparison before drawing a conclusion. The current DOI pattern covers common bare DOIs and can reject uncommon valid suffixes. It never queries a registry.

## 8. Export a small, explicit record

Science fields are allowlisted. The plan does not serialize arbitrary plugin objects, credentials, the process environment or file paths. The study record links evidence by ID to the Markdown digest. This protects against mixing files by accident and keeps the prose out of JSON. Structured geometry can still be confidential. The full coordinate list keeps the example self-contained at the cost of file size. Large studies will need immutable file references and a separate manifest for engine-specific inputs.
