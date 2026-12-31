#!/bin/bash

#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --mem=0

set -euo pipefail

source "${SLURM_SUBMIT_DIR:?}/000.configuration.sh"

module purge
unset LD_LIBRARY_PATH
hash -r
module load "$MODULE_SETUP"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export SLURM_EXPORT_ENV=ALL

action="${1:?Missing action}"
queue="${2:?Missing queue directory}"

echo "Job: $SLURM_JOB_ID"
echo "Node: $(hostname)"
echo "Workers: $SLURM_NTASKS"
echo "Action: $action"
echo "Started: $(date)"

# Preserve Slurm access after module purge.
SRUN="/cm/shared/apps/slurm/current/bin/srun"

[[ -x "$SRUN" ]] || {
    echo "Missing Slurm executable: $SRUN" >&2
    exit 1
}

export PATH="$(dirname "$SRUN"):$PATH"

"$SRUN" --version

"$SRUN" \
    --mpi=none \
    --ntasks="$SLURM_NTASKS" \
    --cpus-per-task="$CPUS_PER_TASK" \
    --cpu-bind=cores \
    --kill-on-bad-exit=0 \
    bash "$SCRIPT_ROOT/queue_worker.sh" \
    "$action" "$queue"

echo "Finished: $(date)"
