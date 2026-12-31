#!/bin/bash

set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/000.configuration.sh"

total=0
denovo_done=0
denovo_running=0
denovo_failed=0
rescore_done=0
rescore_running=0
rescore_failed=0
molecules=0
live_molecules=0
unvalidated_molecules=0

active=$(squeue -h -u "$USER" -o '%A')

is_running() {

    local marker="$1"

    [[ -f "$marker" ]] || return 1

    grep -Fxq "$(cat "$marker")" <<< "$active"

}

printf "%-8s %-8s %-8s %-12s %-12s %12s\n" \
    System Score Method Denovo Rescoring MOL2_Records

for system in $SYSTEMS; do
    for score in $SCORES; do
        for method in $METHODS; do

            dir="$RESULT_ROOT/$system/$score/$method"

            total=$((total + 1))

            dn=PENDING
            rs=PENDING
            n=0

            if [[ -f "$dir/.denovo.done" ]]; then

                dn=DONE
                n=$(cat "$dir/.denovo.count")

                denovo_done=$((denovo_done + 1))
                molecules=$((molecules + n))

            elif is_running "$dir/.denovo.running"; then

                dn=RUNNING
                denovo_running=$((denovo_running + 1))

            elif [[ -f "$dir/.denovo.failed" ||
                    -f "$dir/.denovo.running" ]]; then

                dn=FAILED
                denovo_failed=$((denovo_failed + 1))

            fi

            # Count records written during molecular growth.
            prefix=DRef_ON
            [[ "$method" == DRef ]] || prefix=WRef_OFF

            completed="$dir/${prefix}.completed.denovo_build.mol2"

            if [[ "$dn" != DONE && -f "$completed" ]]; then

                n=$(awk '
                    /^@<TRIPOS>MOLECULE[[:space:]]*$/ {n++}
                    END {print n+0}
                ' "$completed")

                if [[ "$dn" == RUNNING ]]; then

                    live_molecules=$((live_molecules + n))

                else

                    unvalidated_molecules=$((unvalidated_molecules + n))

                fi

            fi

            if [[ -f "$dir/.rescore.done" ]]; then

                rs=DONE
                rescore_done=$((rescore_done + 1))

            elif is_running "$dir/.rescore.running"; then

                rs=RUNNING
                rescore_running=$((rescore_running + 1))

            elif [[ -f "$dir/.rescore.failed" ||
                    -f "$dir/.rescore.running" ]]; then

                rs=FAILED
                rescore_failed=$((rescore_failed + 1))

            fi

            if [[ "$dn" != DONE && "$rs" == PENDING ]]; then
                rs=WAITING
            fi

            printf "%-8s %-8s %-8s %-12s %-12s %12s\n" \
                "$system" "$score" "$method" "$dn" "$rs" "$n"

        done
    done
done

echo
echo "Total de novo calculations: $total"
echo "De novo completed:          $denovo_done"
echo "De novo running:            $denovo_running"
echo "De novo failed/interrupted: $denovo_failed"
echo "Rescoring cases completed:  $rescore_done"
echo "Rescoring cases running:    $rescore_running"
echo "Rescoring cases failed:     $rescore_failed"
echo "Molecules from finished runs:   $molecules"
echo "Records from running cases:     $live_molecules"
echo "Records from unfinished cases:  $unvalidated_molecules"
echo "Total MOL2 records written:     $((molecules + live_molecules + unvalidated_molecules))"

echo
squeue -u "$USER"
