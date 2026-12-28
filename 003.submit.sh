#!/bin/bash

set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/000.configurations.sh"

command -v sbatch >/dev/null
command -v squeue >/dev/null

sha256sum -c "$ANALYSIS_ROOT/input_checksums.sha256"

mkdir -p "$RESULT_ROOT/slurm_logs"

if [[ -f "$RESULT_ROOT/submitted_jobs.txt" ]]; then

    while read -r job; do

        if [[ -n "$(squeue -h -j "$job" 2>/dev/null || true)" ]]; then
            echo "Existing active array: $job" >&2
            exit 1
        fi

    done < "$RESULT_ROOT/submitted_jobs.txt"

fi

pending=$(mktemp "$RESULT_ROOT/slurm_logs/cases.XXXXXXXX.txt")

while read -r score; do

    for method in DRef WRef; do

        dir="$RESULT_ROOT/$method/$score"

        if [[ ! -f "$dir/.denovo.done" ]] || {
            [[ "$AUTO_RESCORE" == yes ]] &&
            [[ ! -f "$dir/Rescore/Similarity/.done" ||
               ! -f "$dir/Rescore/Combined/.done" ]];
        }; then

            echo "$score" >> "$pending"
            break

        fi

    done

done < "$SCRIPT_ROOT/cases.txt"

n=$(wc -l < "$pending")

if [[ "$n" == 0 ]]; then
    echo "All requested experiments are complete."
    rm "$pending"
    exit 0
fi

job=$(sbatch --parsable --export=NONE \
    --chdir="$ROOT" \
    --job-name=Full_DRef \
    --partition="$PARTITION" \
    --time="$WALLTIME" \
    --cpus-per-task="$CPUS_PER_TASK" \
    --exclusive \
    --mem=0 \
    --array="1-$n%$ARRAY_CONCURRENCY" \
    --output="$RESULT_ROOT/slurm_logs/%A_%a.out" \
    --error="$RESULT_ROOT/slurm_logs/%A_%a.err" \
    "$SCRIPT_ROOT/run_denovo.slurm" \
    "$pending")

job="${job%%;*}"

echo "$job" >> "$RESULT_ROOT/submitted_jobs.txt"

echo "Submitted array: $job"
echo "Scoring variants: $n"
echo "Maximum concurrent tasks: $ARRAY_CONCURRENCY"

squeue -j "$job"
