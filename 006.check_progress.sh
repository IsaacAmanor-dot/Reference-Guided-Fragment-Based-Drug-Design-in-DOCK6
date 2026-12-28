#!/bin/bash

set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/000.configurations.sh"

echo

if [[ -f "$MG_ROOT/manifest.json" ]]; then

    echo "Multigrids: GENERATED (validated during setup)"

elif [[ -f "$RESULT_ROOT/slurm_logs/multigrid_job.id" ]]; then

    echo "Multigrid job: $(cat "$RESULT_ROOT/slurm_logs/multigrid_job.id")"

else

    echo "Multigrids: NOT GENERATED"

fi

if [[ ! -f "$SCRIPT_ROOT/cases.txt" ]]; then

    echo "Experiment inputs have not yet been generated."

    squeue -u "$USER"
    exit 0

fi



status() {

    if [[ -f "$1" ]]; then
        echo DONE
    elif [[ -f "$2" ]]; then
        echo FAILED
    else
        echo PENDING/RUNNING
    fi

}

count() {
    if [[ -f "$1" ]]; then
        grep -c '^@<TRIPOS>MOLECULE' "$1" || true
    else
        echo 0
    fi
}

printf "%-23s %-17s %-17s %-17s %9s %9s %9s\n" \
    Experiment Growth Similarity Combined Built SimScore CombScore

while read -r score; do

    for method in DRef WRef; do

        dir="$RESULT_ROOT/$method/$score"

        prefix=DRef_ON
        [[ "$method" == DRef ]] || prefix=WRef_OFF

        printf "%-23s %-17s %-17s %-17s %9s %9s %9s\n" \
            "$method/$score" \
            "$(status "$dir/.denovo.done" "$dir/.denovo.failed")" \
            "$(status "$dir/Rescore/Similarity/.done" "$dir/Rescore/Similarity/.failed")" \
            "$(status "$dir/Rescore/Combined/.done" "$dir/Rescore/Combined/.failed")" \
            "$(count "$dir/$prefix.completed.denovo_build.mol2")" \
            "$(count "$dir/Rescore/Similarity/Rescored_ranked.mol2")" \
            "$(count "$dir/Rescore/Combined/Rescored_ranked.mol2")"

    done

done < "$SCRIPT_ROOT/cases.txt"

echo
squeue -u "$USER"
