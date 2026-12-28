#!/bin/bash

set -eEuo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/../000.configurations.sh"

method="${1:?Missing method}"
score="${2:?Missing scoring function}"
action="${3:?Missing action}"

[[ "$method" == DRef || "$method" == WRef ]]
[[ "$action" == growth || "$action" == rescore || "$action" == all ]]

grep -Fxq "$score" "$SCRIPT_ROOT/cases.txt"

prefix=DRef_ON
[[ "$method" == DRef ]] || prefix=WRef_OFF

dir="$RESULT_ROOT/$method/$score"
completed="$dir/$prefix.completed.denovo_build.mol2"

count() {
    if [[ -f "$1" ]]; then
        grep -c '^@<TRIPOS>MOLECULE' "$1" || true
    else
        echo 0
    fi
}

run_dock() {

    "$DOCK_BIN" \
        -i "$1" \
        -o "$2.dockout" \
        > "$2.stdout.log" 2>&1

    grep -q 'Total elapsed time:' \
        "$2.dockout" "$2.stdout.log"
}

if [[ "$action" == growth || "$action" == all ]]; then

    (
        cd "$dir"

        if [[ -f .denovo.done ]]; then
            [[ -f "$completed" ]]
            exit 0
        fi

        if [[ -e "$prefix.denovo.dockout" || -e "$completed" ]]; then
            echo "Existing incomplete growth: $dir" >&2
            exit 1
        fi

        trap 'touch .denovo.failed' ERR

        echo "Running $method/$score"

        run_dock dn_generic.in "$prefix.denovo"

        [[ -f "$completed" ]]

        mkdir -p Growth_Trees Partial_References

        find . -maxdepth 1 -type f \
            -name '*growth_tree*.mol2' \
            -exec mv -t Growth_Trees -- {} +

        find . -maxdepth 1 -type f \
            \( -name 'Layer*Anchor*reference.mol2' \
            -o -name 'Anchor_*_reference.mol2' \) \
            -exec mv -t Partial_References -- {} +

        rm -f .denovo.failed
        touch .denovo.done

        echo "Completed molecules: $(count "$completed")"
    )

fi

if [[ "$action" == rescore || "$action" == all ]]; then

    [[ -f "$dir/.denovo.done" && -f "$completed" ]]

    n=$(count "$completed")

    for stage in Similarity Combined; do

        (
            cd "$dir/Rescore/$stage"

            if [[ -f .done ]]; then
                [[ "$(count Rescored_ranked.mol2)" == "$n" ]]
                exit 0
            fi

            if [[ "$n" == 0 ]]; then
                touch .empty .done
                exit 0
            fi

            if [[ -e Rescored_ranked.mol2 || -e Rescored.dockout ]]; then
                echo "Existing incomplete rescoring: $PWD" >&2
                exit 1
            fi

            trap 'touch .failed' ERR

            run_dock rescore.in Rescored

            [[ "$(count Rescored_ranked.mol2)" == "$n" ]]

            rm -f .failed
            touch .done

            echo "$method/$score/$stage: $n rescored molecules"
        )

    done

fi
