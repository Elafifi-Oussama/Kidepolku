#!/bin/bash
#SBATCH --job-name=neon-pressure
#SBATCH --partition=small
#SBATCH --nodes=1
#SBATCH --ntasks=96
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --mem=48G
#SBATCH --array=0-39%2
#SBATCH --output=pressure-%A-%a.log

# Submit from the checkout with sbatch --account=... examples/neon_pressure.sbatch.
# Set absolute paths for an installed Python and a compatible MPI LAMMPS.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
: "${KIDEPOLKU_PYTHON:?Set the path to Python with this checkout installed}"
: "${KIDEPOLKU_LMP:?Set the absolute path to the compatible LAMMPS executable}"
: "${KIDEPOLKU_OUTPUT:?Choose a new shared scratch directory for the campaign}"
if (( SLURM_ARRAY_TASK_ID % 10 >= 5 )); then
    : "${KIDEPOLKU_NEON_PLUGIN:?Supply the original plugin directory for M3}"
fi
module load gcc/15.2.0 openmpi/5.0.10
export OMP_NUM_THREADS=1
export PYTHONNOUSERSITE=1
test -x "$KIDEPOLKU_LMP"
test -x "$KIDEPOLKU_PYTHON"
mkdir -p "$KIDEPOLKU_OUTPUT"
launcher=$(mktemp "$KIDEPOLKU_OUTPUT/launch-${SLURM_JOB_ID}.XXXXXX")
cat > "$launcher" <<'LAUNCH'
#!/bin/bash
set -euo pipefail
exec srun --kill-on-bad-exit=1 "$KIDEPOLKU_LMP" "$@"
LAUNCH
chmod 700 "$launcher"
"$KIDEPOLKU_PYTHON" examples/neon_pressure.py \
    --full-task "$SLURM_ARRAY_TASK_ID" --output "$KIDEPOLKU_OUTPUT" --executable "$launcher"
