#!/bin/bash
#SBATCH --job-name=neon-p10
#SBATCH --partition=small
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --time=12:00:00
#SBATCH --mem=16G
#SBATCH --output=neon-p10-%j.log

# Submit from the checkout with --account and --ntasks. No production path.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
case "${SLURM_NTASKS:?}" in
    1|8|32|64) ;;
    *) echo "STOP: choose 1, 8, 32 or 64 MPI ranks." >&2; exit 2 ;;
esac
if [[ $# -gt 1 || ( $# -eq 1 && "$1" != --probe-only ) ]]; then
    echo "STOP: the only optional argument is --probe-only." >&2
    exit 2
fi
: "${KIDEPOLKU_PYTHON:?Set the absolute Python 3.11+ path}"
: "${KIDEPOLKU_LMP:?Set the absolute MPI LAMMPS path}"
: "${KIDEPOLKU_NEON_PLUGIN:?Set the original plugin directory}"
: "${KIDEPOLKU_OUTPUT:?Set a shared scratch directory}"
for target in "$KIDEPOLKU_PYTHON" "$KIDEPOLKU_LMP" "$KIDEPOLKU_NEON_PLUGIN" "$KIDEPOLKU_OUTPUT"; do
    [[ $target == /* ]] || { echo "STOP: absolute paths required." >&2; exit 2; }
done
module load gcc/15.2.0 openmpi/5.0.10
module list
export OMP_NUM_THREADS=1 PYTHONNOUSERSITE=1 PYTHONPATH="$PWD/src"
unset LAMMPS_PLUGIN_PATH
mkdir -p "$KIDEPOLKU_OUTPUT"
job=$(mktemp -d "$KIDEPOLKU_OUTPUT/p10-r${SLURM_NTASKS}-${SLURM_JOB_ID:?}.XXXXXX")
echo "Benchmark directory $job"
cat > "$job/launch" <<'LAUNCH'
#!/bin/bash
set -euo pipefail
cmd=(srun --kill-on-bad-exit=1 --ntasks="$SLURM_NTASKS" "$KIDEPOLKU_LMP" "$@")
if [[ ${PWD##*/} == probe ]]; then
    exec timeout --kill-after=30s 600s "${cmd[@]}"
fi
exec "${cmd[@]}"
LAUNCH
chmod 700 "$job/launch"
"$KIDEPOLKU_PYTHON" -u examples/neon_roihu.py \
    --ranks "$SLURM_NTASKS" --output "$job/results" --executable "$job/launch" "$@"
