# Local scientific benchmarks

| Method | Question | Command from the repository root |
| --- | --- | --- |
| [M26 · Argon NVE](M26.md) | How do signed energy drift and fluctuations change at equal duration when the timestep is halved? | `python developer/benchmarks/m26.py argon-nve` |
| [M27 · Argon NVT](M27.md) | Do two Kidepolku heat baths and a native OpenMM control match the predicted kinetic distribution? | `python developer/benchmarks/m27.py argon-bath` |
| [M38 · Argon energy and forces](M38.md) | Do three local engines agree with the signed analytic pair force and shifted energy? | `python developer/benchmarks/m38.py argon-evidence` |
| [M47 · RMSD](#m47--offline-rmsd-benchmark) | Do raw and fitted RMSDs match known transformations and an independent calculation? | `python developer/benchmarks/m47.py m47.json` |

## M47 · Offline RMSD benchmark

Run one scientific check from a trusted Kidepolku Git checkout. It answers a narrow question. Can the current trajectory reader and RMSD implementation distinguish a rigid motion, a changed geometry and a mirror image on a known five-frame synthetic trajectory?

## Run and repeat

Use an isolated Python environment and a clean application tree. Install the existing optional readers once. The measurement itself uses local files only.

```sh
python -m pip install -e ".[mdanalysis,mdtraj]"
python developer/benchmarks/m47.py m47.json
python developer/benchmarks/m47.py replay.json
python -c "from pathlib import Path as P; print(P('m47.json').read_bytes() == P('replay.json').read_bytes())"
```

Choose new output names. The command displays a table and the SHA-256 of the JSON file. Some MDTraj builds also print DCD format information. Read JSON from the file, never from redirected console output. No numerical data are read from a previous report.

| Exit | Decision | Meaning |
| --- | --- | --- |
| 0 | PASS | All specified controls passed, including the independent comparison. |
| 1 | FAIL | A fixture hash, mapping control or scientific check failed. Investigate the recorded reason before rerunning. |
| 2 | UNVERIFIED | A required reader, qualified version or checkout was unavailable. Fix the prerequisite. An invalid command or unwritable or existing output also exits 2 without a new report. |

For the same checkout and environment the two successful reports should match byte for byte. Across different environments compare the scientific fields against the stated tolerances. The JSON includes the Git revision, script and input hashes, versions, thresholds, times, frame definitions, both series, independent values, worst absolute errors and their zero-based indices. Each series retains the original selection, identity order, transform history and statistical warnings. These checks do not authenticate a checkout.

## What is compared

The [fixture](../../tests/fixtures/trajectory) consists of `backbone.pdb`, `backbone.dcd` and the trusted `backbone.dcd.atoms.json`. All three SHA-256 values are pinned in [m47.py](m47.py). An isolated negative control swaps the first two atom labels in a copy of the map. The original importer must reject the order before any RMSD measurement. The positive control checks both readers' ordered atom identities. MDTraj cannot establish the provenance of an arbitrary unlabelled DCD.

The 12 N, CA, C and O sites of synthetic ALA–GLY–ALA occupy a fixed 5 nm cube. All image flags are zero. The primary reader validates the writer clock, then the no-jump transform uses the supplied images. Times are 0 to 0.04 ps in 0.01 ps steps. Each branch compares all 12 sites with frame zero, once with `align=False` and once with `align=True` on the same sites. Fitting uses uniform weights and a proper [Kabsch rotation](https://doi.org/10.1107/S0567739476001873). The additional rotation check requires a determinant within 10⁻¹² of +1 at every frame.

The following gates follow [the existing M47 controls](../../tests/test_rmsd.py). Input coordinates were constructed in Å. Raw RMSD in nm is `sqrt(sum of squared displacements in Å² / 12) / 10`. Across the five frames the independent sums are 0, 0, 818, 25 and 488 Å². Require absolute error at most 10⁻¹⁴ nm. The first two frames must yield exactly zero in both branches.

| Frame | Planted geometry | Expected fitted result |
| ---: | --- | --- |
| 2 | Rotation and translation | Less than 10⁻¹² nm |
| 3 | One oxygen displaced by 3 Å and 4 Å along two axes | Positive and smaller than raw RMSD |
| 4 | Reflection | Greater than 0.05 nm |

[MDTraj 1.11.2](https://mdtraj.org/) independently reads coordinates in nm. [MDAnalysis 2.11.0](https://docs.mdanalysis.org/2.11.0/documentation_pages/analysis/rms.html) supplies the direct and QCP-fitted reference values. All ten differences must be strictly below 10⁻⁶ nm. MDAnalysis also provides the primary DCD reader. Independence here concerns the alternative coordinate reader and the RMSD calculation. This does not certify every MDTraj RMSD algorithm. The [coverage notes](../../docs/METHOD_COVERAGE_MATRIX.md#ev-rmsd-ref) describe the separate direct MDTraj fit limitation.

Five frames are insufficient for a statistical inefficiency estimate. Both series must warn and withhold the uncertainty. This synthetic check establishes no physical equilibrium, stability, binding or researcher-trial result. It adds no new analysis method, runtime dependency, Studio mode or release authorization.

## Developer verification

With pytest installed, run the benchmark tests explicitly from the checkout. They parse the exported bytes independently, compare repeated records, exercise failure states and plant errors smaller than the reader tolerance but larger than the analytic and rigid-fit limits.

```sh
python -m pytest -q developer/benchmarks tests/test_rmsd.py
mypy --strict developer/benchmarks/*.py
```

This developer tool is intentionally outside the wheel, source distribution and historical candidate manifest. Keep the application and fixture review separate from any decision to extend the benchmark.
