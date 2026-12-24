# Rattle and Kidepolku

Decision on 24 December 2026 after a source and documentation review.
Keep the English researcher interface, Python implementation, existing
engines and tests. Defer Rattle adoption. No Rattle code, dependency,
compiler build, benchmark or proof was added.

## What it could verify

Anthropic's Rattle is a Rust-like language with dependent types. A developer
specifies preconditions and postconditions in AnTT. The toolchain creates
proof obligations for the compiler's intermediate representation. Some are
automatic, others require proofs. The contract still needs independent review.

Consider mapping a force vector to the correct atom. For a list of N atoms,
a mapping must have length N, every value must lie in 1 through N and no
value can repeat. A useful contract would require that a successful check
implies a bijection and that applying the inverse recovers every original
index. An off-by-one error or a duplicate index would violate the contract.
A perfectly bijective map could still interchange two chemically different
atoms. We would still check atom identities and compare against an independent
reference. Likewise, a proof of subtraction cannot decide whether two
electronic energies describe comparable models.

## Where it could fit

| Option | Assessment |
| --- | --- |
| Replace the researcher interface | Keep the current interface. Requiring AnTT proofs from a student would move implementation work into an experiment. |
| Put a native library under Python | Defer. Foreign calls introduce trusted assumptions. A proof for one part would not cover CPython, the wrapper, numerical libraries or the simulation engine. |
| Independent development check | If revisited, first use an isolated executable on synthetic integer mappings. Compare its outputs with Python on valid permutations, duplicates, empty, missing and out-of-range indices. Keep it outside the installation and the runtime. |

The last option would check a separately specified algorithm. Agreement on
test inputs would still be empirical evidence for the Python implementation.
An engine's result, physical assumptions and experimental agreement need their
own validation. Nothing here gives assurance about student-submitted programs.

## Why defer

Anthropic describes an unmaintained research preview with known gaps and
advises against production or untrusted code. The current target is x86-64
Linux. The source build instructions specify AVX2, around 10 GB of disk,
32 GiB of RAM for the compiler build and four to six hours. Those are upstream
estimates. The front end, bootstrap, proof infrastructure and machine model
are among the assumptions. Unproved builds carry no verification guarantee.

Reassess if there is a supported and reviewed toolchain, a reproducible build
for our development environment and a specific recurring failure that warrants
a proof. Measure clean build and check times, memory, proof maintenance and
whether deliberately incorrect implementations fail verification. A separate
decision would be needed before any integration.

## Primary sources

Reviewed at Anthropic revision `3237c1496bb7566637d2bacf51c67d8c984d4e56`.

- [Project status, contracts and foreign interfaces](https://github.com/anthropics/rattle/blob/3237c1496bb7566637d2bacf51c67d8c984d4e56/README.md)
- [Compiler, prerequisites and limitations](https://github.com/anthropics/rattle/blob/3237c1496bb7566637d2bacf51c67d8c984d4e56/rattle/README.md)
- [Guarantees and trusted components](https://github.com/anthropics/rattle/blob/3237c1496bb7566637d2bacf51c67d8c984d4e56/rattle/docs/THREAT_MODEL.md)
