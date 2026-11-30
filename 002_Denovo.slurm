#!/bin/bash
#SBATCH --job-name=DRef_Denovo
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --array=1-4
#SBATCH --partition=rn-long-40core
#SBATCH --time=4-00:00:00

#SBATCH --output=zzz.results/slurm_logs/Denovo.%A_%a.out
#SBATCH --error=zzz.results/slurm_logs/Denovo.%A_%a.err

set -euo pipefail

PROJECT_ROOT="${1:-${SLURM_SUBMIT_DIR:?Missing project root}}"
source "$PROJECT_ROOT/000.config.sh"

module purge
unset LD_LIBRARY_PATH
hash -r
module load "$MODULE_SETUP"

index=$((SLURM_ARRAY_TASK_ID - 1))

[[ "$index" -ge 0 && "$index" -lt "${#CASES[@]}" ]] || exit 1

case_name="${CASES[$index]}"
method="${case_name##*/}"

prefix="DRef_ON"
[[ "$method" == "WRef" ]] && prefix="WRef_OFF"

results="$RESULT_ROOT/$case_name"
input="$INPUT_ROOT/$case_name/dn_generic.in"
completed="$results/${prefix}.completed.denovo_build.mol2"

[[ -s "$input" ]] || {
    echo "Missing input: $input" >&2
    exit 1
}

[[ -x "$DOCK_BIN" ]] || exit 1

[[ -z "$(find "$results" -mindepth 1 -maxdepth 1 -print -quit)" ]] || {
    echo "Results directory is not empty: $results" >&2
    exit 1
}

cd "$results"

trap 'touch .denovo.failed' ERR

echo "Experiment: $case_name"
echo "Node: $(hostname)"
echo "Executable: $DOCK_BIN"
echo "Started: $(date)"

"$DOCK_BIN" \
    -i "$input" \
    -o "${prefix}.denovo.dockout" \
    > "${prefix}.denovo.stdout.log" 2>&1

[[ -s "$completed" ]]

grep -q '^@<TRIPOS>MOLECULE' "$completed"

touch .denovo.done

echo "Completed molecules: $(grep -c '^@<TRIPOS>MOLECULE' "$completed")"
echo "Finished: $(date)"
