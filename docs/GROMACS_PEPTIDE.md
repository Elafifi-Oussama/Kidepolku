# A short peptide startup in GROMACS

In [Studio](STUDIO.md#try-a-peptide-in-water), choose **Engines → GROMACS →
Peptide in water**. The setup, file review and recorded example work offline
with core Kidepolku. For a live run use a local CPU thread-MPI build providing
`gmx`, `amber99sb-ildn.ff` and `spc216.gro`. The tested build is GROMACS
2025.2-Debian_2025.2_1, mixed precision on Linux. Check `gmx --version`
in the environment that starts Studio. A WSL installation needs Studio in WSL.
External MPI builds and native Windows computation are unverified.

## Review and run

The same operations are available in Python. From an installed package, use
a new output directory. Review each printed report before taking the next step.

```python
from importlib.resources import files
from kidepolku import GROMACS, K, nm

pdb = files("kidepolku").joinpath("data/GAG.pdb").read_bytes()
plan = GROMACS(directory="gly-ala-gly").peptide_in_water(
    pdb, padding=1.1 * nm, nacl_pairs=1, temperature=300 * K, steps=100, seed=42
)
print(plan.settings)
print(plan.commands)
print(plan.files["nvt.mdp"])
```

After checking the peptide, charge assumptions, water and salt, run

```python
minimum = plan.minimize(reviewed=True)
print(minimum.report)
```

After reviewing convergence, system composition and the files, run

```python
run = minimum.start_nvt(reviewed=True)
print(run.thermo[0].temperature, run.thermo[-1].temperature)
print(run.directory / "startup.csv")
```

The minimum and startup reports include `heavy_atom_map`. For each
source PDB serial, inspect the residue, original atom name, native GRO ID
and native name. The map uses residue, element and the uncentered position
to within 0.000501 nm per coordinate, allowing for GRO rounding. Ambiguous
matches stop the run. For example, the original terminal O and OXT can
be renamed and reordered. Added hydrogens have no original PDB serial.

Keep the output directory unchanged between stages. File and executable
hashes, the processed topology and the GROMACS version bind the startup to
the inspected minimum. The hashes describe the run files, without authenticating
the author or freezing all system libraries. A new review and fresh directory
are needed for a different protocol. Studio issues single-use confirmations.
Only the latest twelve pending reviews are retained in a local session.

## Scope of the model

* One ASCII PDB up to 128 KiB, one named chain, 3–60 consecutive standard
  residues, at most 600 heavy sites, full occupancies, matching elements,
  N, CA, C, O, complete side chains and final OXT. No alternate sites, chain
  breaks, HETATM, CONECT, explicit atom charges, existing hydrogen atoms, HIS
  or CYS. The span plus twice the padding must fit in 5.6 nm. The actual
  cubic edge must exceed 2 nm and stay within 6 nm. Check the original
  structure and any terminal chemistry yourself. No gap building or pKa model.
* [pdb2gmx](https://manual.gromacs.org/2025.2/onlinehelp/gmx-pdb2gmx.html)
  assigns Amber99SB-ILDN and builds hydrogens. Assume charged termini,
  positive Lys/Arg and negative Asp/Glu. The termini cancel in the formal
  charge. Review the [force-field paper](https://doi.org/10.1002/prot.22711)
  and local `amber99sb-ildn.ff/forcefield.doc` and `tip3p.itp`.
* [editconf](https://manual.gromacs.org/2025.2/onlinehelp/gmx-editconf.html)
  centers the peptide with 1–1.5 nm padding.
  [solvate](https://manual.gromacs.org/2025.2/onlinehelp/gmx-solvate.html)
  uses `spc216.gro` for initial positions. The processed topology supplies
  TIP3P, with charges −0.834, +0.417, +0.417 e.
  [genion](https://manual.gromacs.org/2025.2/onlinehelp/gmx-genion.html)
  replaces one SOL per ion with monovalent Na⁺ or Cl⁻. Choose 0–5 extra
  pairs in addition to the required counterions. These are counts, without
  a target molarity. A neutral salt-free setup skips ion preprocessing and
  replacement. The cut-off, zero-step `ions.mdp` only prepares that replacement.
* [grompp](https://manual.gromacs.org/2025.2/onlinehelp/gmx-grompp.html)
  and [mdrun](https://manual.gromacs.org/2025.2/onlinehelp/gmx-mdrun.html)
  use 1.0 nm real-space and van der Waals cutoffs, PME and energy/pressure
  dispersion correction. Check the processed MDPs and `expanded.top`.
  Steepest descent uses a 0.01 nm initial step, at most 1,000 steps and
  requires logged convergence with maximum force below 500 kJ/mol/nm.
  This is a startup criterion. Failure blocks dynamics even on a zero exit.
  Each native invocation has a 120 s timeout. The profile uses one CPU
  thread and never overrides preprocessor warnings.
* The optional second stage uses leapfrog NVT for 50–500 steps, multiples
  of ten, at 1 fs per step. V-rescale acts on the whole system with 0.5 ps
  coupling time and 273–330 K target. The positive integer seed up to
  900000000 controls ion placement, velocity generation and the thermostat.
  Dynamics constrain bonds involving hydrogen and use rigid TIP3P water.
  Inspect [MDP options](https://manual.gromacs.org/2025.2/user-guide/mdp-options.html)
  and the actual `mdout.mdp` before interpreting the result.
* [energy](https://manual.gromacs.org/2025.2/onlinehelp/gmx-energy.html)
  reads the EDR. Check time, energy closure and kinetic temperature at
  every step including step zero. For these chains, degrees of freedom are
  `3 × atoms − 3 − peptide hydrogens − 3 × water molecules`. Compare
  that count to the thermostat group in `grompp.txt`. `startup.csv` uses ps,
  K, MPa (native bar divided by ten) and kJ/mol for cell energies.
  `nvt.xtc` is written every ten steps. Keep the processed inputs, command
  logs, `plan.json`, `minimized.json` and `startup.json` with the trajectory.
  Inspect native files for private paths and licensed material before sharing.

## Measured startup checks

The synthetic fixtures use RDKit 2025.09.6, `MolFromSequence` for GAG and
GKG, explicit hydrogens, ETKDGv3 seed 42, then MMFF94 optimization capped
at 1,000 iterations. Hydrogens were removed before saving the ATOM rows
and END. Both minimizations of the isolated conformers returned success.
The controls below use the Python settings above, varying the chain and
number of extra salt pairs. All three processed systems were neutral.

| Peptide | Extra pairs | Na⁺ / Cl⁻ | Waters before → after | Atoms | Steps to minimum | Max force (kJ/mol/nm) | T at 0 → 0.1 ps (K) |
| --- | ---: | --- | --- | ---: | ---: | ---: | --- |
| Gly–Ala–Gly | 1 | 1 / 1 | 858 → 856 | 2597 | 400 | 479.016 | 299.179 → 204.648 |
| Gly–Ala–Gly | 0 | 0 / 0 | 858 → 858 | 2601 | 457 | 417.495 | 303.955 → 196.278 |
| Gly–Lys–Gly | 0 | 0 / 1 | 1195 → 1194 | 3622 | 524 | 461.359 | 298.892 → 187.007 |

The first run gave 13 added hydrogens, a 2.95940 nm cube, 5,207 kinetic
degrees of freedom and a minimized potential of −40,231.758 kJ/mol.
[The recording](../src/kidepolku/studio/peptide-startup.json) contains its
101 derived samples and file hashes. Values may differ across builds.
Temperatures change substantially over these 0.1 ps runs. The duration is
shorter than one thermostat coupling time. These checks do not establish
equilibration, structural stability, a converged pressure or suitability
of the force field for a research question.

Across the 303 startup records, the largest difference between reported
temperature and `2 Kinetic / (dof × R)` was 0.00002221 K using
`R = 0.008314462618 kJ/mol/K`. The maximum absolute residual in
`total − potential − kinetic` was 0.001953125 kJ/mol. These consistency
checks use the same native energies, so they cannot independently validate
the Hamiltonian or thermodynamic sampling.

Run `python -m pytest -q tests/test_gromacs_peptide.py`. Three native tests
require `gmx`. With Playwright and Chromium available, run
`CHROMIUM=/usr/bin/chromium SETUP_NATIVE_TEST=1 node tests/studio_gromacs.cjs`
to include the live local build, minimum and startup in the UI checks.
