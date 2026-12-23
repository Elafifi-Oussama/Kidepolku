export const examples = {
  python: {
    title: "argon.py",
    hint: "Local draft. This panel does not run Python or regenerate the previews. Run the example from the repository root to prepare both input files.",
    text: `from examples import (
    lennard_jones_lammps as lj,
)
from kidepolku import LAMMPS

argon = lj.argon_simulation()
plan = LAMMPS(
    directory="argon-plan"
).prepare(argon, 2000)
print(plan.directory)
`,
  },
  native: {
    title: "in.lammps · reference",
    hint: "Read-only output of the unchanged example. Stage in.lammps and system.data together on the centre. This preview does not track editor changes.",
    text: `# Kidepolku single-species Lennard-Jones
units real
atom_style atomic
boundary p p p
read_data system.data
pair_style lj/cut 8.5125
pair_coeff 1 1 0.2380497131931166 3.405
pair_modify shift yes tail no
neigh_modify delay 0 every 1 check yes
timestep 2
velocity all create 85 42 mom yes rot no dist gaussian
fix integrate all nvt temp 85 85 200
thermo 10
thermo_style custom step temp press pe ke etotal
thermo_modify norm no lost error format float %.16g
dump frames all custom 500 trajectory.dump id x y z
dump_modify frames sort id pbc yes format float %.16g
run 2000
`,
  },
  slurm: {
    title: "run.sbatch · editable",
    hint: "Template only. Check partition, module and launcher for your centre. Set the allocation in Jobs. This exact draft is used for review.",
    text: `#!/bin/bash
#SBATCH --job-name=kp-argon
#SBATCH --time=00:05:00
#SBATCH --ntasks=1
#SBATCH --output=slurm-%j.out

set -eu
# Adapt modules and partition before use.
command -v lmp
test -r system.data
test -r in.lammps
srun lmp -in in.lammps
`,
  },
};

export const guidance = {
  prepare:
    "Copy the Python example into a local file at the repository root. Run it in your Kidepolku environment. Review both generated files before staging them via the official portal.",
  connect:
    "Choose your centre above. Open its official portal in a new tab. Use Connect for a personal FirecREST token. No portal password belongs here.",
  files:
    "Open Files and choose a text output. Remote previews require a session. Check the SHA-256 status before saving a local copy.",
  watch:
    "In Jobs, refresh the queue, select a job and choose Watch. When the job finishes, return to Jobs to locate its standard output. Failed jobs can have useful logs too.",
};
