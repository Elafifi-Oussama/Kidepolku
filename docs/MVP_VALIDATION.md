# Validation report · 0.3.0rc1

25 December 2026, prepared by Claude for Oussama Elafifi. This report answers the [acceptance criteria](MVP_ACCEPTANCE.md).
It also lists what failed on the way and what is still open. Every number comes
from a run made for this version. Raw results are in
[`docs/validation/mvp`](validation/mvp).

Computer: two x86-64 cores, 8 GB, Linux, no GPU. Engines: LAMMPS 22 Jul 2025
update 6, OpenMM 8.6.1, GROMACS 2026.3, PySCF 2.15.1, Psi4 1.11, NWChem 7.3.1,
xTB 6.8.0, TBLite 0.8.0, MOPAC 23.2.6, DFTB+ 26.1, CP2K 2026.2 and Quantum
ESPRESSO 7.6.

## Result

| # | Criterion | Result |
| --- | --- | --- |
| 1 | One study file reaches every kind of study | Met. Live PubChem lookup not tested |
| 2 | Same fluid words on three engines in NVE, NVT and NPT | Met |
| 3 | Two atoms are exact on each engine | Met |
| 4 | Temperature on target with at least 64 seeds | Met, 64 to 256 seeds |
| 5 | Agreement with Monte Carlo in four states | Met, 36 of 36, after one fix |
| 6 | Published quantum energies | Met on PySCF, Psi4 and NWChem |
| 7 | Studio runs a fluid from start to reopening | Met on Linux and on the Windows runtime under Wine |
| 8 | Not slower and smaller on disk | Met for OpenMM and GROMACS. LAMMPS is 10% faster and writes 0.8 MB more |
| 9 | Clear messages and exit codes | Met |
| 10 | Full test suite with real engines | Met, 1,937 passed, 0 failed, 16 skipped |
| 11 | No high security finding open | Met. One low finding is open |
| 12 | Linux installer in an empty folder | Met |
| 13 | Windows setup is identical when built twice | Met. **Not tested on real Windows** |
| 14 | Earlier evidence and Python calls unchanged | Met |

## 1. The GROMACS temperature

Claude's first review of this project reported GROMACS 0.13 K above its target with
p = 0.0045. **That claim was wrong.** It rested on twelve seeds. Their scatter was
0.12 K by chance, while the true scatter between seeds is 0.24 K, so the error
was underestimated by half.

Argon, 85 K, 1.35 g/cm³, 216 atoms, 100 ps, first fifth discarded, new seeds:

| Engine | Seeds | Mean (K) | z | Scatter between seeds (K) |
| --- | --- | --- | --- | --- |
| GROMACS | 256 | 84.9925 ± 0.0152 | −0.49 | 0.243 |
| LAMMPS | 64 | 84.9976 ± 0.0135 | −0.18 | 0.108 |
| OpenMM | 64 | 85.0029 ± 0.0140 | +0.21 | 0.112 |

A first set of 64 GROMACS seeds gave 85.058 ± 0.031 K, z = +1.89. It was not
significant, but it was too close to the old question to ignore, so a separate set
of 256 seeds was run. A real offset above about 0.04 K is excluded for this state.

## 2. Comparison with an independent Monte Carlo program

`developer/validation/ljts_mc.c` samples the same truncated and shifted model
with Metropolis moves. It uses no forces, no time step and no thermostat, and it
shares no code with any engine. It was first checked against exact two-particle
integrals. All four differences were below 0.51 standard errors.

The rules were written before the first run: errors come from the scatter of 16
seeds, p values from Student's t, and Holm correction at 0.01 for all 36
comparisons.

| State | Quantity | Reference | LAMMPS | OpenMM | GROMACS |
| --- | --- | --- | --- | --- | --- |
| Argon liquid, 85 K, 1.35 g/cm³ | temperature (K) | 85 | 85.001 ± 0.027 | 85.005 ± 0.029 | 85.000 ± 0.070 |
| Argon liquid, 85 K, 1.35 g/cm³ | pressure (MPa) | 9.697 ± 0.060 | 9.79 ± 0.14 | 9.94 ± 0.31 | 9.44 ± 0.19 |
| Argon liquid, 85 K, 1.35 g/cm³ | energy (kJ/mol) | −4.95987 ± 0.00026 | −4.95811 ± 0.00056 | −4.9591 ± 0.0012 | −4.96084 ± 0.00090 |
| Krypton, 287.28 K, 1.4625 g/cm³ | temperature (K) | 287.28 | 287.264 ± 0.087 | 287.193 ± 0.093 | 287.28 ± 0.24 |
| Krypton, 287.28 K, 1.4625 g/cm³ | pressure (MPa) | 37.119 ± 0.019 | 36.91 ± 0.15 | 37.04 ± 0.17 | 36.91 ± 0.19 |
| Krypton, 287.28 K, 1.4625 g/cm³ | energy (kJ/mol) | −4.43090 ± 0.00046 | −4.4292 ± 0.0030 | −4.4291 ± 0.0021 | −4.4336 ± 0.0025 |
| Xenon gas, 398.67 K, 0.071 g/cm³ | temperature (K) | 398.67 | 398.614 ± 0.055 | 398.627 ± 0.053 | 398.61 ± 0.13 |
| Xenon gas, 398.67 K, 0.071 g/cm³ | pressure (MPa) | 1.72243 ± 0.00010 | 1.7234 ± 0.0013 | 1.7214 ± 0.0012 | 1.7222 ± 0.0010 |
| Xenon gas, 398.67 K, 0.071 g/cm³ | energy (kJ/mol) | −0.280194 ± 0.000071 | −0.2767 ± 0.0028 | −0.2820 ± 0.0020 | −0.2791 ± 0.0013 |
| Methane liquid, 140 K, 10 MPa | temperature (K) | 140 | 140.002 ± 0.030 | 140.005 ± 0.027 | 139.991 ± 0.058 |
| Methane liquid, 140 K, 10 MPa | energy (kJ/mol) | −6.7320 ± 0.0014 | −6.7351 ± 0.0023 | −6.7340 ± 0.0043 | −6.7430 ± 0.0081 |
| Methane liquid, 140 K, 10 MPa | density (g/cm³) | 0.390326 ± 0.000070 | 0.39052 ± 0.00012 | 0.39051 ± 0.00025 | 0.39096 ± 0.00048 |

The temperature reference is the exact target. The other references are Monte Carlo
means of eight seeds.

**36 of 36 comparisons pass.** The largest single difference is the LAMMPS argon
energy, 0.04% or t = 2.85. Alone it would have p = 0.010. Among 36 tests that is
expected by chance, but a small time step effect cannot be excluded.

### A failure that was found and fixed

The first campaign passed 35 of 36. The OpenMM energy of the dilute gas was
−0.2558 ± 0.0028 instead of −0.2802 kJ/mol, 9% off with t = 8.6.

- Cause: Langevin friction of 10/ps slows diffusion, so the gas kept the even
  density of its starting grid far beyond the 80 ps that were discarded.
- Test of the cause: with 1/ps the energy became −0.2772 ± 0.0019 kJ/mol.
- Fix: a Nose–Hoover chain, as in LAMMPS. The four OpenMM states were run again
  with the same seeds and rules. They were run a third time after a later speed
  change. The table shows the third run.

### Equation of state

The PeTS equation of state by another group (Heier et al. 2018) agrees with the
Monte Carlo values to 0.6% for liquid energy and density and 1.1% for the argon
pressure. It differs by 3.3% for the krypton pressure and by 6% for the gas
energy. For the gas the exact second virial term decides: −0.2818 kJ/mol for this
system. Monte Carlo gives −0.2802 and PeTS −0.2982, so the equation is less
accurate there. The krypton difference was not studied further. All three engines
agree with Monte Carlo at that state.

## 3. Checks with an exact answer

- **Two atoms.** Energy, pressure and temperature of one pair at five distances,
  across the periodic boundary, agree with algebra on every engine. LAMMPS reads
  the temperature 1.2 parts per million low, because it rounds the Boltzmann
  constant.
- **Energy conservation.** For a bound pair the energy error grows with the time
  step to the power 2.01 (LAMMPS), 2.01 (OpenMM) and 1.96 (GROMACS). Theory gives 2.
- **Liquid.** The same test on the liquid failed at first, with 1.46, 1.23 and
  0.92. The force of the cut potential jumps at 2.5 σ. In double precision the
  liquid gives 1.23 with the jump and 2.03 without it. This belongs to the
  published model, not to an engine. The drift stays below 0.005 kJ/mol per atom
  and nanosecond from 1 to 8 fs.
- **Quantum energies.** Water in STO-3G has a published energy of
  −74.942079928192 hartree. PySCF and Psi4 agree to 4 × 10⁻¹³ and NWChem to
  2 × 10⁻¹⁰. H₂ at 1.4 bohr gives −1.11671. The textbook prints −1.1167.

## 4. How honest is the error of a single run?

A user sees an error from one run. Over all states and engines the true scatter
between seeds was 0.45 to 2.3 times the quoted error, 1.0 in the middle. The error
is therefore about right, but it can be **two times too small in a short run**.
The highest ratios come mostly from quantities where many of the 16 runs already
refused to give an error. Use several seeds for a publication.

## 5. Speed, memory and disk

100 ps of 216 argon atoms in NVE on one core, compared with the older route:

| Engine | Time (s) | Peak memory (MB) | Disk (MB) |
| --- | --- | --- | --- |
| LAMMPS | 5.0 → 4.5 | 41 → 31 | 2.4 → 3.2 |
| OpenMM | 298 → 18 | 94 → 59 | 228 → 1.3 |
| GROMACS | 9.1 → 2.8 | 109 → 31 | 429 → 3.0 |

The older route read and stored every step. The new one samples every tenth.
Times come from one run each and depend on the computer. A test fails if a run
folder grows above its limit.

## 6. Software tests

| Where | Passed | Failed | Skipped |
| --- | --- | --- | --- |
| Linux with all engines | 1,937 | 0 | 16 |
| Linux, exactly as `install/linux.sh` leaves it | 1,877 | 0 | 76 |
| Windows runtime under Wine | 1,604 | 9 | 239 |

- The 16 skips are 15 tests that need an external neon plugin and one that must
  be requested. The other skips on Linux need programs that the installer does
  not contain, such as Psi4 and Vina.
- The Linux installation was tested one commit before the final one. That commit
  changed how one protein file is written. The final installer was then checked
  with `doctor --test` and three example studies.
- None of the 9 Windows failures is a known program error. Six need files or a
  command that the test arrangement did not provide, one is a Linux cluster
  script, one is a symbolic link that Wine reports differently, and one is the
  rounding difference named in section 9.
- Two Windows files stopped early, because Wine 9 lacks a function that Python
  uses to copy files. In one of them the 16 tests that do not copy files pass. The
  other tests a GROMACS route.
- All eight browser tests of Studio pass in Chromium.
- The 46 test files behind the earlier evidence are unchanged.
- `ruff` and strict `mypy` report nothing in 315 files.

## 7. Security review

Claude read the Studio server, study files, engine calls, file readers and downloads.
Two automatic review agents could not be loaded, so nobody else has checked this.

| Finding | Severity | State |
| --- | --- | --- |
| A shared protein or complex run folder could run Python code when it was continued. OpenMM stores a `PythonForce` as a pickle. Shown with a working example. | High | Fixed. Five variants are tested |
| A study file could name a Windows network path and make Windows send the login to that server | Medium | Fixed |
| Windows could start `gmx.exe` from the current folder instead of the installed one | Medium | Fixed for Python 3.12 and later |
| Another local user could hold Studio threads open with silent connections | Low | Fixed |
| A run folder can hold a small compressed file that expands to a very large one | Low | Open. Do not continue run folders from strangers |

Checked and found sound: Studio listens only on the local address and requires an
exact host, origin and random token. Uploads, sizes and project identifiers are
checked. Engine input takes method, basis, solvent and element names only from
fixed lists. No shell, `eval` or unescaped HTML is used. Downloads go to fixed
addresses and never follow a redirect.

## 8. Installers

- **Linux.** `install/linux.sh` ran from an empty shell into an empty folder.
  Every download has a fixed hash. LAMMPS, OpenMM and GROMACS then gave the exact
  pair energy. The package list targets AVX2. The first list was solved for
  AVX-512 by accident and would have failed on older cluster nodes.
- **Windows.** `Kidepolku-Setup.exe` was built twice from separate folders with
  identical bytes. The wheel has identical content in every build. Its compressed
  bytes depend on the zlib library of the Python that builds it. Under Wine it was installed, updated, used and removed. A file
  placed in its folder by the user survived removal. PySCF, xTB, TBLite and MOPAC
  gave the same energies as on Linux in all printed digits, and the infrared
  spectrum of water was the same. Studio passed its browser test.
- Trying the Windows package found errors that Linux could not show: xTB writes
  invalid JSON with its own path, OpenMM cannot load from a folder with `ä`, a
  recorded hash changed with the line endings, and an exploded OpenMM run was
  reported as a result. All four are fixed.

## 9. Open limits

**Not tested**

- A real Windows computer. Windows results come from the real Windows programs
  under Wine, a compatibility layer on Linux. The setup program is not signed,
  so Windows will warn.
- CSC Roihu, Slurm, MPI across nodes, GPUs and macOS.
- Live PubChem, UniProt and PDB searches. This workspace blocks them. The tests
  use recorded answers.
- The GitHub workflow in its new form. It has not run yet.
- ORCA, because it needs a licence, and the external neon plugin.
- Independent researchers. The [hold on v1.0](RELEASE_DECISION.md) stays.

**Not possible yet**

- Mixtures, charged fluids and liquids of molecules in a `fluid` study.
- Restart of a fluid, GPU use and MPI launch.
- Protein studies longer than 2 ps for each stage. They are a start check.
- Quantum studies beyond closed-shell molecules of H, C, N, O and F.
- GROMACS in the Windows package.
- OpenMM on Windows in a folder with letters outside the local character set,
  when short file names are switched off. A clear message says what to do.

**Known differences**

- The LAMMPS build for Windows is update 4. The Linux build is update 6.
- One geometry test differs on the Windows runtime by 1.2 × 10⁻⁶ degrees with a
  limit of 10⁻⁶. It concerns the angle between two rings and has no practical effect.

## Repeat it

```bash
python developer/validation/validate.py run OUT && python developer/validation/validate.py report OUT
python developer/validation/exact.py drift OUT
python developer/validation/exact.py quantum OUT
python developer/benchmarks/fluid_speed.py 100 216
```

The campaign takes less than an hour on two cores.
