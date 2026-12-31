#!/bin/bash

set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/../000.configuration.sh"

action="${1:?Missing action}"
queue="${2:?Missing queue directory}"

mapfile -t tasks < "$queue/tasks.tsv"

exec 9>"$queue/queue.lock"

failed=0

while true; do

    # Claim the next available calculation.
    flock -x 9

    index=$(cat "$queue/next")

    if [[ "$index" -ge "${#tasks[@]}" ]]; then

        flock -u 9
        break

    fi

    printf '%s\n' "$((index + 1))" > "$queue/next"

    flock -u 9

    IFS=$'\t' read -r system score method <<< "${tasks[$index]}"

    echo "Worker ${SLURM_PROCID:-0}: $system/$score/$method"

    if ! bash "$SCRIPT_ROOT/run_case.sh" \
        "$action" "$system" "$score" "$method"
    then

        failed=1

    fi

done

exit "$failed"
