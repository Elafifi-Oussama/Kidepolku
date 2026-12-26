# Every tool of every engine · [العربية](TOOLS_AR.md)

Kidepolku has its own words for the common studies and checks them. The engines
can do much more. This page is about reaching all of it from one place.

## Find a tool

```bash
kidepolku tools                       # how many tools each engine has
kidepolku tools viscosity             # search by name, description or topic
kidepolku tools لزوجة                 # the topics are also in Arabic
kidepolku tools --engine LAMMPS --all
```

Each installed engine is asked for its own list. An engine that is missing on
your computer is shown from a list that was made in the same way on another one.
In Studio open **Tools**. The label of a tool says how you use it:

| Label | Meaning |
| --- | --- |
| Checked | Kidepolku writes it for a word of the study and compares it with an independent result |
| Written | Kidepolku writes it, but it was never compared with an independent result. The force may have been compared with the derivative of the same engine's energy |
| Runs here | A GROMACS command, a Quantum ESPRESSO program or an xTB option that Kidepolku can start |
| Native line | Written in a study below `native`, for LAMMPS, GROMACS and OpenMM |
| Python | A class or module for your own script |
| Input file | A keyword of the engine's own input file |

## Analyse any run with GROMACS

A study can end with GROMACS tools. They run on the result of **each** engine,
because Kidepolku turns the last stage of a LAMMPS or OpenMM run into a GROMACS
trajectory with the same molecules.

```text
tool msd: -sel water_O -trestart 0.5
tool hbond: -r water -t water
tool rms:
  groups: ethanol ethanol
```

The options are those of GROMACS. The groups are `System`, each molecule such as
`water`, and each of its atoms such as `water_O`. Tools that ask for groups take
them in order after `groups`. The same works later, on a finished run:

```bash
kidepolku tool msd --on simulation-runs/001/LAMMPS -- -sel water_O
kidepolku tool rms --on simulation-runs/001/LAMMPS --groups ethanol ethanol
```

Each call gets a numbered folder below `tools` with the command, the hashes of
the inputs, the messages and the files. A tool can read what an earlier one
wrote, such as `anaeig` after `covar`. `energy` and `bar` read GROMACS energy
files, so they need a GROMACS run.

## Write native lines in a study

```text
native LAMMPS:
  compute vacf all vacf
  fix out all ave/time 10 1 10 c_vacf[4] file vacf.dat

stage run: 100 ps
  ensemble: NVT
  native GROMACS:
    pull = no

native OpenMM:
  wall = mm.CustomExternalForce("k*z^2")
  wall.addGlobalParameter("k", 10.0)
  for i in atoms["water.O"]:
      wall.addParticle(i, [])
  system.addForce(wall)
```

- The lines reach the engine unchanged. The starting energy is verified without
  them. What they add gets the [general check](#the-general-check-of-native-lines),
  which is **not** a comparison with an independent result.
- Lines for the whole study are given to every stage and removed after it. A
  file that they write holds the last stage.
- LAMMPS interactions such as `pair_style mie/cut` belong to the whole study.
  Parameter files beside the study are copied into the run.
- GROMACS lines can name the groups of the study, such as `water` or `water_O`.
- An option that a word already sets is refused, and the word is named.
- With `engine: all`, engines without native lines are left out, because they
  would calculate something else.
- Lines that start other programs, run Python in LAMMPS, or read and write
  outside the run folder are refused. OpenMM lines may only create forces.
  A study from someone else cannot run a program this way.

## The general check of native lines

Kidepolku cannot know the physics behind a line in another language. It can
calculate the starting structure with and without your lines and compare. Every
run does this first. To do only this, which takes a few seconds:

```bash
kidepolku run mine.study --check
```

In Studio press **Check** and then **Test the native lines**. You get:

- **The starting energy** without and with your lines, and the largest change of a
  force. A wrong unit shows here. LAMMPS reads kcal/mol and Å, OpenMM and GROMACS
  read kJ/mol and nm.
- **Whether the forces follow from the energy.** Kidepolku moves the atoms a
  little and compares the change of the energy with the work of the forces.

| Answer | Meaning |
| --- | --- |
| The forces follow from the energy | Good. The lines act as one consistent potential |
| They add forces but no energy | Right for friction, random forces and a constant push. If a LAMMPS fix has an energy, add `fix_modify NAME energy yes` |
| **The forces do not follow from the energy** | A mistake in most cases: a wrong table, one wrong unit, or a potential that is cut where it is not zero |
| They change neither | Right for output lines, and for lines that act only with time |
| Too small to compare | The change is below what the engine resolves |

After the run you are also told if a file that your lines asked for is missing,
empty or all zero, if a GROMACS tool returned only zeros, and if the total energy
changed in an NVE stage.

An example with xenon shows the use. The three-body term `atm` with a reach of
9.5 Å agrees with its energy to 0.1%. With a reach of 6 Å the energy jumps when
three atoms come near the edge, the difference is 25 to 40%, and the check warns.
In an NVE run of 2 ps the total energy of 108 atoms then changes by 26 kJ/mol, and by
13 with a reach of 9.5 Å. Both are the same with timesteps of 5, 2.5 and 1 fs. So the
cutoffs are the reason and a shorter timestep does not help.

**What it cannot find:** a wrong but consistent parameter, such as a depth that
is 10% too large, a wrong pressure of a fix, or a line that acts only later. For
these you need an independent result.

## Start any engine program

```bash
kidepolku tool xtb -- molecule.xyz --ohess
kidepolku tool pw.x -- -i silicon.in
kidepolku tool cp2k -- -i water.inp
```

The program runs in the current folder exactly as in a terminal. Kidepolku adds
a record of the command, the input hashes and the new files in
`kidepolku-tools`.

## Install more engines on Linux

`install/linux.sh` installs LAMMPS, GROMACS, OpenMM, xTB, tblite, MOPAC and
PySCF. One more command adds the others, each in a folder of its own:

```bash
bash install/more.sh $HOME/kidepolku all
bash install/more.sh $HOME/kidepolku ambertools psi4      # or only some
```

All six need about 2.3 GB of downloads and 7.5 GB of disk space.

## Limits

- The list holds names. A LAMMPS build without a package lacks its styles, and
  the installed LAMMPS is asked, so your list can be shorter or longer.
- The Windows setup has no GROMACS, so the tools that run on finished studies
  need Linux. Their descriptions are still in the list.
- GROMACS tools read the last stage only, in single precision.
- The 3D view in Studio shows up to 6000 atoms and 60 structures.
