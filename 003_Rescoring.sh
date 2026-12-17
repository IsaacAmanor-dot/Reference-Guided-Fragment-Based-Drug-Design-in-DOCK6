#!/bin/bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/000.config.sh"

module purge
unset LD_LIBRARY_PATH
hash -r
module load "$MODULE_SETUP"

[[ -x "$DOCK_BIN" ]] || {
    echo "Missing executable: $DOCK_BIN" >&2
    exit 1
}

run_rescore() {

    local mode="$1"
    local input="$2"
    local output_prefix="$3"
    local n_completed="$4"

    local ranked="${output_prefix}_ranked.mol2"
    local dockout="${output_prefix}.dockout"
    local logfile="${output_prefix}.stdout.log"
    local marker=".rescore_${mode}"

    [[ -s "$input" ]] || {
        echo "Missing input: $input" >&2
        return 1
    }

    if [[ -f "${marker}.done" && -s "$ranked" ]]; then

        local existing_count
        existing_count=$(grep -c '^@<TRIPOS>MOLECULE' "$ranked" || true)

        [[ "$existing_count" -eq "$n_completed" ]] || {
            echo "Existing rescored molecule count differs." >&2
            return 1
        }

        echo "$mode rescoring already completed."
        return 0

    fi

    for file in "$ranked" "$dockout" "$logfile"; do
        [[ ! -e "$file" ]] || {
            echo "Existing output: $file" >&2
            return 1
        }
    done

    echo "Rescoring: $mode"

    if ! "$DOCK_BIN" \
        -i "$input" \
        -o "$dockout" > "$logfile" 2>&1
    then
        touch "${marker}.failed"
        return 1
    fi

    if [[ ! -s "$ranked" ]]; then
        echo "Missing ranked output: $ranked" >&2
        touch "${marker}.failed"
        return 1
    fi

    local n_ranked
    n_ranked=$(grep -c '^@<TRIPOS>MOLECULE' "$ranked" || true)

    echo "Completed molecules: $n_completed"
    echo "Rescored molecules:  $n_ranked"

    if [[ "$n_completed" -ne "$n_ranked" ]]; then
        echo "Molecule counts differ: $mode" >&2
        touch "${marker}.failed"
        return 1
    fi

    rm -f "${marker}.failed"
    touch "${marker}.done"
}

rescore_case() (

    local case_name="$1"
    local method="${case_name##*/}"

    local prefix="DRef_ON"
    [[ "$method" == "WRef" ]] && prefix="WRef_OFF"

    local results="$RESULT_ROOT/$case_name"
    local scripts="$SCRIPT_ROOT/$case_name"

    local completed="$results/${prefix}.completed.denovo_build.mol2"

    [[ -f "$results/.denovo.done" && -s "$completed" ]] || {
        echo "De novo calculation incomplete: $case_name" >&2
        return 1
    }

    cd "$results"

    local n_completed
    n_completed=$(grep -c '^@<TRIPOS>MOLECULE' "$completed" || true)

    [[ "$n_completed" -gt 0 ]] || {
        echo "No completed molecules: $case_name" >&2
        return 1
    }

    echo
    echo "Experiment: $case_name"
    echo "Started: $(date)"

    if ! run_rescore \
        similarity \
        "$scripts/rescore.in" \
        "Rescored_${prefix}" \
        "$n_completed"
    then
        touch .rescore.failed
        return 1
    fi

    if ! run_rescore \
        combined \
        "$scripts/rescore_combined.in" \
        "Rescored_Combined_${prefix}" \
        "$n_completed"
    then
        touch .rescore.failed
        return 1
    fi

    rm -f .rescore.failed
    touch .rescore.done

    echo "Rescoring completed: $case_name"
    echo "Finished: $(date)"
)

# Rescore all experiments or selected experiments.
if [[ "$#" -gt 0 ]]; then
    selected_cases=("$@")
else
    selected_cases=("${CASES[@]}")
fi

for case_name in "${selected_cases[@]}"; do

    case "$case_name" in
        TAN_m50/DRef|TAN_m50/WRef|TAN_m100/DRef|TAN_m100/WRef)
            ;;
        *)
            echo "Invalid experiment: $case_name" >&2
            exit 1
            ;;
    esac

done

failed=0

for case_name in "${selected_cases[@]}"; do

    if ! rescore_case "$case_name"; then
        echo "Rescoring failed: $case_name" >&2
        failed=1
    fi

done

if [[ "$failed" -ne 0 ]]; then
    echo "One or more rescoring calculations failed." >&2
    exit 1
fi

echo
echo "All requested rescoring calculations completed."
