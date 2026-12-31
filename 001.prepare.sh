#!/bin/bash

set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/000.configuration.sh"

exec 9>"$LIBRARY_ROOT/.preparation.lock"

flock -n 9 || {
    echo "Another preparation process is running." >&2
    exit 1
}

module purge
unset LD_LIBRARY_PATH
hash -r
module load "$MODULE_SETUP"

[[ -x "$DOCK_BIN" ]] || {
    echo "Missing executable: $DOCK_BIN" >&2
    exit 1
}

"$ANALYSIS_PYTHON" -c 'import numpy, scipy, matplotlib'

"$ANALYSIS_PYTHON" "$SCRIPT_ROOT/prepare_systems.py" "$@"
