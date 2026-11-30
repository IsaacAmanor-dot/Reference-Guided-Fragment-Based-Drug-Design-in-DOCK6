#!/bin/bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/000.config.sh"

JOB_RECORD="$RESULT_ROOT/submitted_jobs.txt"

[[ ! -e "$JOB_RECORD" ]] || {
    echo "Existing submission record: $JOB_RECORD" >&2
    exit 1
}

sha256sum -c "$ANALYSIS_ROOT/input_checksums.sha256"

for case_name in "${CASES[@]}"; do

    for input in \
        dn_generic.in \
        rescore.in \
        rescore_combined.in
    do
        [[ -s "$SCRIPT_ROOT/$case_name/$input" ]] || {
            echo "Missing input: $case_name/$input" >&2
            exit 1
        }
    done

    [[ -z "$(find "$RESULT_ROOT/$case_name" \
        -mindepth 1 -maxdepth 1 -print -quit)" ]] || {
        echo "Existing results: $case_name" >&2
        exit 1
    }

done

growth_id=$(sbatch --parsable \
    --chdir="$ROOT" \
    --partition="$PARTITION" \
    --time="$WALLTIME" \
    --output="$LOG_ROOT/Denovo.%A_%a.out" \
    --error="$LOG_ROOT/Denovo.%A_%a.err" \
    "$ROOT/002_Denovo.slurm" "$ROOT")

growth_id="${growth_id%%;*}"

printf 'DENOVO_JOB=%s\n' "$growth_id" > "$JOB_RECORD"

echo "De novo array: $growth_id"

squeue -j "$growth_id"
