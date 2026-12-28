#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1

set -euo pipefail

source "${SLURM_SUBMIT_DIR:?}/000.configurations.sh"

module purge
unset LD_LIBRARY_PATH
hash -r
module load "$MODULE_SETUP"

mapfile -t pending < "$1"

score="${pending[$((SLURM_ARRAY_TASK_ID-1))]:?Invalid array index}"

echo "Scoring function: $score"
echo "Started: $(date)"

failed=0

for method in DRef WRef; do

    if ! bash "$SCRIPT_ROOT/run_case.sh" \
        "$method" "$score" growth
    then
        failed=1
    fi

done

if [[ "$AUTO_RESCORE" == yes ]]; then

    for method in DRef WRef; do

        if ! bash "$SCRIPT_ROOT/run_case.sh" \
            "$method" "$score" rescore
        then
            failed=1
        fi

    done

fi

echo "Finished: $(date)"

exit "$failed"
