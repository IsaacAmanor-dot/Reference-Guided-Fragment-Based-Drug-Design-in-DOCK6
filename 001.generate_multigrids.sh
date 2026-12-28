#!/bin/bash

set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/000.configurations.sh"

case " $SCORES " in

    *" FPS_Multigrid "*) ;;

    *)
        echo "FPS Multigrid not selected."
        exit 0
        ;;

esac

mkdir -p "$RESULT_ROOT/slurm_logs"

# Prevent duplicate multigrid submissions.
exec 8>"$RESULT_ROOT/slurm_logs/multigrid_submit.lock"

flock -n 8 || {
    echo "Another multigrid submission is active."
    exit 1
}

if "$ANALYSIS_PYTHON" \
    "$SCRIPT_ROOT/generate_multigrids.py" status
then

    echo "Reusing validated multigrids."
    exit 0

else

    rc=$?

    [[ "$rc" == 1 && ! -e "$MG_ROOT" ]] || exit "$rc"

fi

# Inspect and validate generation inputs before submission.
"$ANALYSIS_PYTHON" \
    "$SCRIPT_ROOT/generate_multigrids.py" prepare

jobfile="$RESULT_ROOT/slurm_logs/multigrid_job.id"

if [[ -f "$jobfile" ]]; then

    old=$(cat "$jobfile")

    [[ -z "$(squeue -h -j "$old" 2>/dev/null || true)" ]] || {
        echo "Multigrid job already queued or running: $old"
        exit 1
    }

fi

job=$(sbatch --parsable --export=NONE \
    --chdir="$ROOT" \
    --job-name=DRef_MultiGrid \
    --partition="$PARTITION" \
    --time="$MG_WALLTIME" \
    --nodes=1 \
    --ntasks=1 \
    --cpus-per-task=1 \
    --exclusive \
    --mem=0 \
    --output="$RESULT_ROOT/slurm_logs/Multigrid_%j.out" \
    --error="$RESULT_ROOT/slurm_logs/Multigrid_%j.err" \
    "$SCRIPT_ROOT/generate_multigrids.slurm")

job="${job%%;*}"

echo "$job" > "$jobfile"

echo "Multigrid job: $job"

squeue -j "$job"
