#!/bin/bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/000.config.sh"

status() {

    local stage="$1"
    local directory="$2"

    if [[ -f "$directory/.${stage}.failed" ]]; then
        echo "FAILED"
    elif [[ -f "$directory/.${stage}.done" ]]; then
        echo "DONE"
    else
        echo "PENDING/RUNNING"
    fi
}

count_molecules() {

    local file="$1"

    if [[ -s "$file" ]]; then
        grep -c '^@<TRIPOS>MOLECULE' "$file" || true
    else
        echo 0
    fi
}

printf "%-12s %-18s %-18s %-18s %10s %10s %10s\n" \
    "Experiment" "DeNovo" "Similarity" "Combined" \
    "Completed" "SimScore" "CombScore"

for case_name in "${CASES[@]}"; do

    results="$RESULT_ROOT/$case_name"
    method="${case_name##*/}"

    prefix="DRef_ON"
    [[ "$method" == "WRef" ]] && prefix="WRef_OFF"

    completed="$results/${prefix}.completed.denovo_build.mol2"
    similarity="$results/Rescored_${prefix}_ranked.mol2"
    combined="$results/Rescored_Combined_${prefix}_ranked.mol2"

    printf "%-12s %-18s %-18s %-18s %10s %10s %10s\n" \
        "$case_name" \
        "$(status denovo "$results")" \
        "$(status rescore_similarity "$results")" \
        "$(status rescore_combined "$results")" \
        "$(count_molecules "$completed")" \
        "$(count_molecules "$similarity")" \
        "$(count_molecules "$combined")"

done

if [[ -f "$RESULT_ROOT/submitted_jobs.txt" ]]; then
    echo
    cat "$RESULT_ROOT/submitted_jobs.txt"
fi

echo
squeue -u "$USER"
