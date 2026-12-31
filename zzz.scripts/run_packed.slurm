#!/bin/bash

#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --exclusive
#SBATCH --mem=0

set -euo pipefail

source "${SLURM_SUBMIT_DIR:?}/000.configuration.sh"

module purge
unset LD_LIBRARY_PATH
hash -r
module load "$MODULE_SETUP"

# Each DOCK calculation uses one CPU.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

action="${1:?Missing action}"
queue="${2:?Missing queue directory}"

workers="${SLURM_CPUS_PER_TASK:?Missing CPU allocation}"

[[ "$workers" -ge 1 && "$workers" -le 96 ]]
[[ "$action" == denovo || "$action" == rescore ]]
[[ -s "$queue/tasks.tsv" ]]
[[ -x "$DOCK_BIN" ]]

command -v xargs >/dev/null

# Validate the task manifest.
awk '
    NF != 3 {bad=1}
    END {exit bad}
' "$queue/tasks.tsv"

# Determine available CPUs independently of OpenMP settings.
available=$("$ANALYSIS_PYTHON" -c 'import os; print(len(os.sched_getaffinity(0)))')

if [[ "$available" -lt "$workers" ]]; then
    echo "Insufficient available CPUs: $available" >&2
    exit 1
fi

echo "Job: $SLURM_JOB_ID"
echo "Node: $(hostname)"
echo "Executable: $DOCK_BIN"
echo "Action: $action"
echo "Available CPUs: $available"
echo "Concurrent workers: $workers"
echo "Calculations: $(wc -l < "$queue/tasks.tsv")"
echo "CPU affinity: $(grep Cpus_allowed_list /proc/self/status)"
echo "Started: $(date)"

# Dispatch independent serial calculations.
xargs \
    -r \
    -n 3 \
    -P "$workers" \
    bash -c '
        [[ "$#" -eq 4 ]] || exit 1

        bash "$SCRIPT_ROOT/run_case.sh" "$@" || exit 1
    ' _ "$action" \
    < "$queue/tasks.tsv"

echo "Finished: $(date)"
