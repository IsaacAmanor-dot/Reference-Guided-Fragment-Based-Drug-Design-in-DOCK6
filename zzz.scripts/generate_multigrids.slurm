#!/bin/bash

set -euo pipefail

source "${SLURM_SUBMIT_DIR:?}/000.configurations.sh"

module purge
unset LD_LIBRARY_PATH
hash -r
module load "$MODULE_SETUP"

mkdir -p "$(dirname "$MG_ROOT")"

# Protect the receptor grid cache against simultaneous generation.
exec 9>"${MG_ROOT}.lock"

flock -n 9 || {
    echo "Another multigrid generation is active."
    exit 1
}

echo "Started: $(date)"

"$ANALYSIS_PYTHON" -u \
    "$SCRIPT_ROOT/generate_multigrids.py" generate

echo "Finished: $(date)"
