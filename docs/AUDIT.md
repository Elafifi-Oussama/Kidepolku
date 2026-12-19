# Starting point and migration record

The initial workspace contained one regular file, the supplied 13,032-byte `Pasted text.txt`. It was read in full before implementation. The workspace root had no Git checkout or history. A search of the connected GitHub installations for Kidepolku, including archived repositories, returned no matches. This establishes only what was visible during this session.

The original source, Slurm kit and academic prototype were unavailable. This is a new implementation of the described behavior in a local repository. No existing source was modified, deleted or copied. Compatibility with unpublished code remains unverified.

| Described item | Treatment in Milestone 1 |
| --- | --- |
| `kidepolku.py` | Recreated dimension algebra, water charges, inspection and warnings as small modules. English diagnostics carry stable codes. Arabic localization can reuse those codes later. |
| `demo.py` | Recreated the 1,000-molecule example in `examples/water_check.py` and added an XYZ fixture. Explicit grid placement avoids coincident copies. |
| `run_kidepolku.sbatch` | Replaced the described hand-written template with a validated dry-run renderer. It can only print a message. |
| CSC guide | Documented safe local use, template assumptions and site checks still needed. |
| Academic prototype | Recreated the stated question, hypothesis, result, citation, evidence and Markdown behavior. Added evidence identity checks and a digest linking the draft to its record. |
| Reported demo results | Converted the stated density, zero charge, incompatible units, large step and missing seed into regression tests. |

When the original files become available, retain a copy, run both demos on the same inputs and compare units, charges, warning thresholds, constructor signatures and scheduler directives. Reconcile differences explicitly before promising backward compatibility.
