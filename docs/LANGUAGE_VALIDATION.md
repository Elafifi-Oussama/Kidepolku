# Validation of the study language · 0.4.0.dev0

What was compared, with which numbers, and what was not. The
[report on 0.3.0rc1](MVP_VALIDATION.md) covers simple fluids and still applies.

Raw numbers are in [validation/language](validation/language). Repeat the first
two parts with `python developer/validation/language.py FOLDER`.

Engines: LAMMPS 22 Jul 2025, OpenMM 8.6.1, GROMACS 2026.3 (mixed precision),
PySCF 2.15.1, Psi4 1.11, NWChem 7.3.0 on Linux.

## 1. Starting energies of simulations

Thirteen systems were translated and their energy was compared by term with the
reference program in `_reference.py`. They cover rigid and flexible molecules, rings of
three and four atoms, impropers, sulfur, ions, two charge methods, both mixing rules,
1–4 factors, a torsion phase of 37.5°, a shifted potential and a tail correction.

All 190 terms are within the tolerance. The largest differences are in kJ/mol for boxes
of 160 to 1500 atoms.

| Term | LAMMPS | OpenMM | GROMACS |
| --- | --- | --- | --- |
| bonds | < 0.0001 | < 0.0001 | 0.0014 |
| angles | < 0.0001 | < 0.0001 | 0.0070 |
| torsions | < 0.0001 | < 0.0001 | 0.017 |
| Lennard-Jones | < 0.0001 | 0.13 | 0.17 |
| Coulomb | 0.021 | 0.0049 | 0.073 |

- OpenMM and GROMACS count the pairs of equal atoms in the tail correction in another
  way. This explains their Lennard-Jones difference.
- LAMMPS refused rigid methane, because its SHAKE cannot fix four bonds at one atom.
- The reference reproduces the Madelung constant of rock salt to 2 × 10⁻⁸.
- Tests change one angle constant, or every charge of water, by 0.2% in the native file of
  each engine. Exactly that term is reported, and the run is refused.
- In 126 more starts of water and of acetamide in water, the Coulomb energy of GROMACS
  differed by up to 7 × 10⁻⁷ of the numbers that cancel in it. The tolerance is 10⁻⁶.

The check uses a finer Coulomb mesh than the run. At `accuracy: 1e-5` the mesh of a run
adds up to 3 kJ/mol to the energy of 500 water molecules, which is 0.01%.

## 2. Molecular energies

Fourteen calculations on eight molecules, with charge −1, 0 and +1, multiplicity 1 to 3,
and elements up to arsenic. The columns give the difference from PySCF in microhartree.
One microhartree is 0.0026 kJ/mol.

| Molecule, charge, multiplicity | Method | Functions | Energy (hartree) | Psi4 | NWChem |
| --- | --- | --- | --- | --- | --- |
| water 0, 1 | RHF 6-31G* | 19 | −76.01050500 | 0.000 | 0.000 |
| water 0, 1 | B3LYP 6-31G* | 19 | −76.40873082 | 0.000 | −0.050 |
| water 0, 1 | PBE0 def2-TZVP | 43 | −76.37731426 | 0.000 | −0.040 |
| water +1, 2 | UHF cc-pVDZ | 24 | −75.63187259 | 0.000 | 0.000 |
| water +1, 2 | B3LYP 6-31+G* | 23 | −75.95366001 | 0.000 | 0.147 |
| oxygen 0, 3 | PBE def2-SVP | 28 | −150.06576139 | 0.000 | −0.041 |
| oxygen 0, 3 | BLYP 6-31G* | 30 | −150.31426420 | 0.007 | −0.061 |
| silane 0, 1 | PBE0 cc-pVDZ | 38 | −291.74133338 | 0.026 | 0.211 |
| HGa–AsH 0, 1 | RHF def2-SVP | 74 | −4158.01377901 | 0.000 | 0.001 |
| HGa–AsH 0, 1 | PBE def2-SVP | 74 | −4160.71725135 | −1.269 | −1.680 |
| hydrogen chloride 0, 1 | RHF cc-pVTZ | 48 | −460.10675333 | 0.000 | 0.000 |
| methyl 0, 2 | UHF 6-311G** | 36 | −39.57284911 | 0.000 | 0.000 |
| nitrite −1, 1 | PBE0 aug-cc-pVDZ | 69 | −204.97766670 | −0.003 | 0.006 |
| phosphine 0, 1 | B3LYP 3-21G | 19 | −341.39327961 | −0.001 | −0.097 |

Hartree–Fock agrees to 0.001 microhartree. Density functionals agree to 0.21 for light
elements and to 1.7 for gallium and arsenic, which is the difference between the radial
grids. The largest difference of a force component is 7 × 10⁻⁶ hartree/bohr.

Water with RHF/6-31G* gives a bond of 0.09473 nm and modes at 1826.5, 4070.5 and
4188.7 cm⁻¹ with PySCF and with Psi4. The published values are 0.0947 nm and 1827, 4070
and 4189 cm⁻¹.

The count of basis functions found a real mistake during development. PySCF read the
functions of every element in a file for one symbol, 51 instead of 19 for water. The
result was refused, and the cause was removed.

## 3. Dynamics

**Energy conservation.** 216 rigid waters and 12 chloromethane molecules, 2 fs, shifted
potential, 50 ps without a thermostat.

| | Drift in 50 ps | Fluctuation of the total | Fluctuation of the kinetic energy |
| --- | --- | --- | --- |
| LAMMPS | 0.07 kJ/mol | 0.63 | 53 |
| OpenMM | −0.34 kJ/mol | 0.82 | 55 |
| GROMACS | 1.84 kJ/mol | 0.72 | 56 |

The largest drift equals 0.3 K. The total fluctuates 65 to 85 times less than the kinetic
energy, so constraints, forces and integrator fit together.

**Water at 298.15 K and 1 bar.** 512 rigid SPC/E molecules, cutoff 0.9 nm with tail
correction. The errors come from eight blocks of one run.

| | Averaged | Density (g/cm³) | Temperature (K) | First O–O peak |
| --- | --- | --- | --- | --- |
| LAMMPS | 64 ps | 1.0017 ± 0.0009 | 298.03 ± 0.23 | 2.93 at 0.272 nm |
| OpenMM | 64 ps | 0.9988 ± 0.0025 | 297.93 ± 0.33 | 3.00 at 0.272 nm |
| GROMACS | 160 ps | 1.0003 ± 0.0022 | 297.98 ± 0.34 | 2.97 at 0.272 nm |

[Sanz and others](https://doi.org/10.1103/PhysRevLett.92.255701) published 1.000 g/cm³ for
this model at 300 K.

**Averages from independent seeds.** 216 rigid SPC/E molecules at 0.997 g/cm³ and 298.15 K,
90 ps of NVT for each seed. The error is the standard error over seeds.

| Engine | Timestep | Seeds | Temperature (K) | Potential energy (kJ/mol) |
| --- | --- | --- | --- | --- |
| LAMMPS | 2 fs | 3 | 298.06 ± 0.33 | −46.714 ± 0.028 |
| GROMACS | 2 fs | 8 | 298.42 ± 0.31 | −46.695 ± 0.018 |
| OpenMM | 2 fs | 6 | 298.37 ± 0.27 | −46.840 ± 0.028 |
| GROMACS | 0.5 fs | 11 | 298.02 ± 0.25 | −46.801 ± 0.016 |

At 2 fs OpenMM lies 0.145 ± 0.033 kJ/mol below GROMACS, 0.3% of the energy and more than
chance allows. With a timestep of 0.5 fs GROMACS moves down by 0.106 ± 0.024 and agrees
with OpenMM. The translation is the same in all runs, so the difference comes from the
timestep. LAMMPS and GROMACS use velocity Verlet and measure the temperature at full steps.
OpenMM uses another scheme. [Asthagiri and Beck](https://doi.org/10.1021/acs.jctc.3c01153)
describe the cause for this very model: rigid water at 2 fs shares its energy unevenly
between translation and rotation. Use 0.5 to 1 fs when differences of 0.3% matter.

**Starting structures.** Runs from many seeds showed that GROMACS crashed for 3 of 24 starts
and that LAMMPS stopped far above the minimum. Both are corrected. Afterwards all 164 runs
passed, 100 on GROMACS and 32 on each other engine, with pure water and with acetamide in
water. See [decision 24](DECISIONS.md).

**Thermostats.** Each thermostat of each engine was run once with NVT and once with NPT on
216 waters and 10 methanol molecules for 24 ps. This found that LAMMPS heated rigid
molecules under a Langevin bath, 304.0 K for a target of 300 K. After the correction the
same study gives 300.6 ± 0.6 K. The cause is described in
[decision 22](DECISIONS.md).

## 4. Tools and native lines

GROMACS tools read the runs of every engine through a trajectory that Kidepolku writes.
The question is whether they receive the right atoms, box, charges and elements. For 200
SPC/E waters and 6 ethanol molecules, 101 saved structures of 10 ps on each engine, a
separate NumPy calculation gave the same numbers:

| Tool | Compared | LAMMPS | OpenMM | GROMACS |
| --- | --- | --- | --- | --- |
| `msd` | largest difference of the curve, nm² | 5e-7 of 0.18 | 5e-7 of 0.12 | 5e-7 of 0.16 |
| `hbond` | difference in the number of bonds, 11 structures | 0 of about 350 | 0 | 0 |
| `rdf` | largest difference of g(r) | < 0.0005 of 3.0 | < 0.0005 | < 0.0005 |
| `dipoles` | largest difference, debye | < 0.001 of 106 | < 0.001 of 88 | 0.001 of 74 |
| `density` | mean, kg/m³, expected 950.0 | 950.0 | 950.0 | 950.0 |

The first version of this route counted **no** hydrogen bonds in water. GROMACS knows an
element by its atomic number, and the topology did not name it. The number is written now,
and the test suite repeats three of these comparisons on each engine. The tools themselves
are not validated here, only what they are given. Other tools were run but not compared.

Native lines were checked for reaching the engine. `pair_style mie/cut` with exponents 12
and 6 repeats the energies, temperatures and pressures of the checked Lennard-Jones run
over 200 steps to 1e-6. A native OpenMM spring holds the atom that it names.

All other native lines get a general check of the starting structure, which compares
energies with forces. It was tried on right and wrong lines:

| Lines | Answer |
| --- | --- |
| Mie 14-6 for xenon | agree. The energy equals a separate NumPy sum to 1e-9 |
| Mie with the depth in kelvin instead of kcal/mol | warns: very strong, check the units |
| A table of Lennard-Jones | no alarm |
| The same table with forces × 4.184, × −1 or × 1.1 | warns in all three cases |
| Stillinger-Weber and Tersoff silicon on a perfect cubic lattice | agree |
| Axilrod-Teller-Muto for xenon, reach 9.5 Å | agree, to 0.1% |
| The same with a reach of 6 Å | warns, 25 to 40% difference for three starts |
| Water with a plain Coulomb cutoff, and with `coul/wolf` | warns. Both are known not to conserve energy exactly |
| Water with the shifted force `coul/dsf` | agree |
| `spring`, `restrain` and `efield` with `energy yes` | agree |
| `spring` without it, `langevin`, `addforce`, a GROMACS field | forces without energy |

The check cannot find a wrong parameter that is consistent. It is not a validation of
the method behind a line.

`install/linux.sh` and `install/more.sh all` were run in an empty folder. B3LYP/def2-SVP
water gave the same energy on PySCF, Psi4 and NWChem from that folder within
0.0002 kJ/mol. Quantum ESPRESSO and DFTB+ start there, but were not run without their data.

## 5. Software

- 2142 tests pass with all engines above and 17 are skipped, because they need data or
  programs that were not installed. Ruff and mypy in strict mode report nothing. In a fresh
  installation made by `linux.sh` and `more.sh all`, 2068 pass and 69 are skipped.
- 134 of the tests are new for the language, among them wrong translations that must be
  caught, refusals, stopped runs and file names that try to leave the folder of Studio.
- The language page was run in Chromium in English and Arabic at four window widths, with a
  real run on three engines.
- The Windows setup of version 0.4.0.dev0 was installed with Wine. `doctor --test`, a mixture
  on LAMMPS and OpenMM, and a radical on PySCF gave the expected results there.
- The setup of version 0.5.0.dev1 was installed with Wine as well. `doctor --test`, the list of
  tools, the Studio server and a xenon run with a native Mie potential worked.
- The first page and the tools page were run in Chromium in both languages at five widths.
  The test also measures the contrast of all visible text.

## Not tested

- The Windows package of version 0.4.0.dev0 ran one mixture on LAMMPS and OpenMM from Studio
  on a real Windows 11 computer. The rest was tested with Wine only.
- GROMACS tools other than the five above, and native lines beyond the general check of section 4.
- The automatic test on GitHub passes on Linux. On Windows it failed on commit e662201,
  because two tests assumed optional packages. The same files now pass under Wine with
  these packages removed. The corrected test has not run on GitHub yet.
- Roihu, Mahti and Puhti, MPI and GPUs.
- Runs longer than 200 ps, more than 2000 atoms, and mixtures against experiment.
- OpenFF itself. The numbers show that the engines receive the same force field, not that
  the force field is right for a question.
- Frequencies above 12 atoms, and optimization of floppy or metallic molecules.
- Excited states. Unrestricted calculations can stop at one, and nothing here detects it
  except a comparison between engines.
