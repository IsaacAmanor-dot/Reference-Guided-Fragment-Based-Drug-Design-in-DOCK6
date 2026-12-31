#!/bin/bash

set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/../000.configuration.sh"

action="${1:?Missing action}"
system="${2:?Missing system}"
score="${3:?Missing score}"
method="${4:?Missing method}"

[[ " $SYSTEMS " == *" $system "* ]]
[[ " $SCORES " == *" $score "* ]]
[[ " $METHODS " == *" $method "* ]]

[[ "$action" == denovo || "$action" == rescore ]]

inputs="$INPUT_ROOT/$system/$score/$method"
results="$RESULT_ROOT/$system/$score/$method"

prefix=DRef_ON
[[ "$method" == DRef ]] || prefix=WRef_OFF

completed="$results/${prefix}.completed.denovo_build.mol2"

mkdir -p "$results"

exec 8>"$results/.case.lock"

flock -n 8 || {
    echo "Calculation already locked: $system/$score/$method"
    exit 1
}

count_molecules() {
    [[ -f "$1" ]]

    awk '
        /^@<TRIPOS>MOLECULE[[:space:]]*$/ {n++}
        END {print n+0}
    ' "$1"
}

run_dock() {
    local input="$1"
    local output="$2"

    [[ -s "$input" ]]
    [[ ! -e "$output.dockout" ]]
    [[ ! -e "$output.stdout.log" ]]

    # DOCK rewrites its input parameter file.
    local execution_input="${output}.in"

    [[ ! -e "$execution_input" ]]

    cp -- "$input" "$execution_input"
    chmod u+w "$execution_input"

    "$DOCK_BIN" \
        -i "$execution_input" \
        -o "$output.dockout" \
        > "$output.stdout.log" 2>&1

    grep -q 'Total elapsed time:' \
        "$output.dockout" \
        "$output.stdout.log"
}

marker="$results/.$action"

if [[ -f "$marker.done" ]]; then
    echo "Already completed: $action $system/$score/$method"
    exit 0
fi

printf '%s\n' "${SLURM_JOB_ID:-local}" > "$marker.running"

cleanup() {
    local rc=$?

    rm -f "$marker.running"

    if [[ "$rc" -ne 0 ]]; then
        touch "$marker.failed"
        echo "FAILED: $action $system/$score/$method" >&2
    fi
}

trap cleanup EXIT

echo "Experiment: $system/$score/$method"
echo "Action: $action"
echo "Node: $(hostname)"
echo "Started: $(date)"

cd "$results"

if [[ "$action" == denovo ]]; then

    if [[ -e "$completed" ||
          -e "${prefix}.denovo.dockout" ||
          -e "${prefix}.denovo.stdout.log" ]]; then

        echo "Existing incomplete de novo outputs: $results" >&2
        exit 1
    fi

    run_dock \
        "$inputs/dn_generic.in" \
        "${prefix}.denovo"

    [[ -f "$completed" ]]

    n=$(count_molecules "$completed")

    mkdir -p Growth_Trees/Completed
    mkdir -p Growth_Trees/All
    mkdir -p Partial_References

    find . -maxdepth 1 -type f \
        -name '*growth_tree_completed*.mol2' \
        -exec mv -t Growth_Trees/Completed -- {} +

    find . -maxdepth 1 -type f \
        -name '*growth_tree*.mol2' \
        -exec mv -t Growth_Trees/All -- {} +

    find . -maxdepth 1 -type f \
        \( -name 'Layer*Anchor*reference.mol2' \
        -o -name 'Anchor_*_reference.mol2' \) \
        -exec mv -t Partial_References -- {} +

    printf '%s\n' "$n" > .denovo.count

    echo "Completed molecules: $n"

else

    [[ -f .denovo.done ]]
    [[ -f .denovo.count ]]
    [[ -f "$completed" ]]

    n=$(cat .denovo.count)

    [[ "$(count_molecules "$completed")" -eq "$n" ]]

    if [[ -f .rescore_input.sha256 ]]; then

        sha256sum --quiet -c .rescore_input.sha256

    else

        "$ANALYSIS_PYTHON" \
            "$SCRIPT_ROOT/molecule_ids.py" create \
            "$completed" \
            "$results/rescore_input.mol2" \
            "$results/molecule_ids.tsv"

        "$ANALYSIS_PYTHON" \
            "$SCRIPT_ROOT/molecule_ids.py" verify \
            "$results/rescore_input.mol2" "$n"

        sha256sum \
            "$completed" \
            "$results/rescore_input.mol2" \
            "$results/molecule_ids.tsv" \
            > .rescore_input.sha256

    fi

    for stage in Similarity Combined Tanimoto; do

        (
            directory="$results/Rescore/$stage"

            mkdir -p "$directory"

            cd "$directory"

            if [[ -f .done ]]; then

                if [[ "$n" -gt 0 ]]; then

                    "$ANALYSIS_PYTHON" \
                        "$SCRIPT_ROOT/molecule_ids.py" verify \
                        Rescored_ranked.mol2 "$n"

                else
                    [[ -f .empty ]]
                fi

                exit 0

            fi

            if [[ "$n" -eq 0 ]]; then

                touch .empty .done
                exit 0

            fi

            run_dock \
                "$inputs/rescore_${stage,,}.in" \
                Rescored

            [[ -s Rescored_ranked.mol2 ]]

            "$ANALYSIS_PYTHON" \
                "$SCRIPT_ROOT/molecule_ids.py" verify \
                Rescored_ranked.mol2 "$n"

            touch .done

            echo "$system/$score/$method/$stage: $n rescored"

        )

    done

fi

rm -f "$marker.failed"

touch "$marker.done"

echo "Finished: $(date)"
