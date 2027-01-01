#!/bin/bash

set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/000.configuration.sh"

action="${1:-denovo}"
workers="${2:-96}"
selected_system="${3:-all}"

[[ "$action" == denovo || "$action" == rescore ]]

[[ "$workers" =~ ^[0-9]+$ ]]
[[ "$workers" -ge 1 && "$workers" -le 96 ]]

if [[ "$selected_system" != all ]]; then

    [[ " $SYSTEMS " == *" $selected_system "* ]]

fi

command -v sbatch >/dev/null
command -v squeue >/dev/null

checksums="$ANALYSIS_ROOT/Preparation/All_Systems/input_checksums.sha256"

sha256sum --quiet -c "$checksums"

echo "PASS: All prepared input checksums verified."

manifest="$SCRIPT_ROOT/tasks.tsv"

[[ -s "$manifest" ]]

exec 7>"$RESULT_ROOT/.submit.lock"

flock -n 7 || {
    echo "Another submission is in progress." >&2
    exit 1
}

record="$RESULT_ROOT/submitted_jobs.tsv"

active=$(squeue -h -u "$USER" -o '%A')

if [[ -f "$record" ]]; then

    while IFS=$'\t' read -r job rest; do

        if grep -Fxq "$job" <<< "$active"; then

            echo "Existing active experiment job: $job" >&2
            exit 1

        fi

    done < "$record"

fi

queue=$(mktemp -d "$RESULT_ROOT/slurm_logs/queue.XXXXXXXX")


touch "$queue/tasks.tsv"

declare -A seen

while IFS=$'\t' read -r system score method input result; do

    result="${result%$'\r'}"

    [[ " $SYSTEMS " == *" $system "* ]]
    [[ " $SCORES " == *" $score "* ]]
    [[ " $METHODS " == *" $method "* ]]

    key="$system/$score/$method"

    [[ -z "${seen[$key]+x}" ]] || {
        echo "Duplicate manifest entry: $key" >&2
        exit 1
    }

    seen[$key]=1

    [[ "$input" == "$INPUT_ROOT/$key" ]]
    [[ "$result" == "$RESULT_ROOT/$key" ]]

    if [[ "$selected_system" != all &&
          "$selected_system" != "$system" ]]; then

        continue

    fi

    [[ ! -f "$result/.$action.done" ]] || continue

    if [[ "$action" == rescore &&
          ! -f "$result/.denovo.done" ]]; then

        echo "Not ready for rescoring: $key"
        continue

    fi

    prefix=DRef_ON
    [[ "$method" == DRef ]] || prefix=WRef_OFF

    if [[ "$action" == denovo &&
          ( -e "$result/${prefix}.denovo.dockout" ||
            -e "$result/${prefix}.denovo.stdout.log" ||
            -e "$result/${prefix}.completed.denovo_build.mol2" ) ]]; then

        echo "Blocked by incomplete outputs: $key"
        continue

    fi

    printf '%s\t%s\t%s\n' \
        "$system" "$score" "$method" \
        >> "$queue/tasks.tsv"

done < <(tail -n +2 "$manifest")

expected=0

for system in $SYSTEMS; do
    for score in $SCORES; do
        for method in $METHODS; do

            [[ -n "${seen[$system/$score/$method]+x}" ]] || {
                echo "Missing task: $system/$score/$method" >&2
                exit 1
            }

            expected=$((expected + 1))

        done
    done
done

[[ "${#seen[@]}" -eq "$expected" ]]

n=$(wc -l < "$queue/tasks.tsv")

if [[ "$n" -eq 0 ]]; then

    echo "No ready pending calculations."
    exit 0

fi

slots="$workers"

if [[ "$n" -lt "$workers" ]]; then

    slots="$n"

fi

# Run directly within an existing Slurm allocation.
if [[ "${RUN_INTERACTIVE:-0}" == 1 ]]; then

    [[ -n "${SLURM_JOB_ID:-}" ]] || {
        echo "An interactive Slurm allocation is required." >&2
        exit 1
    }

    allocated="${SLURM_CPUS_PER_TASK:-1}"

    available=$(
        "$ANALYSIS_PYTHON" -c             'import os; print(len(os.sched_getaffinity(0)))'
    )

    [[ "$allocated" =~ ^[0-9]+$ ]]
    [[ "$allocated" -ge 1 ]]
    [[ "$available" -ge 1 ]]

    if [[ "$slots" -gt "$allocated" ]]; then
        slots="$allocated"
    fi

    if [[ "$slots" -gt "$available" ]]; then
        slots="$available"
    fi

    logfile="$queue/Interactive.${SLURM_JOB_ID}.log"

    echo "Execution mode: INTERACTIVE"
    echo "Allocation: $SLURM_JOB_ID"
    echo "Node: $(hostname)"
    echo "Calculations: $n"
    echo "Concurrent workers: $slots"
    echo "Queue: $queue"
    echo "Log: $logfile"

    SLURM_SUBMIT_DIR="$ROOT" \
    SLURM_CPUS_PER_TASK="$slots" \
        bash "$SCRIPT_ROOT/run_packed.slurm" \
        "$action" "$queue" 2>&1 | tee "$logfile"

    echo "Interactive execution completed."

    exit 0

fi

job=$(sbatch --parsable \
    --chdir="$ROOT" \
    --job-name="DRef_${action}" \
    --partition="$PARTITION" \
    --time="$WALLTIME" \
    --nodes=1 \
    --ntasks=1 \
    --cpus-per-task="$slots" \
    --hint=nomultithread \
    --exclusive \
    --mem=0 \
    --output="$RESULT_ROOT/slurm_logs/Packed.%j.out" \
    --error="$RESULT_ROOT/slurm_logs/Packed.%j.err" \
    "$SCRIPT_ROOT/run_packed.slurm" \
    "$action" "$queue")

job="${job%%;*}"

printf '%s\t%s\t%s\t%s\n' \
    "$job" "$action" "$slots" "$queue" \
    >> "$record"

echo
echo "Submitted job: $job"
echo "Total calculations: $n"
echo "Concurrent workers: $slots"
echo "Partition: $PARTITION"
echo "Queue: $queue"

squeue -j "$job"
