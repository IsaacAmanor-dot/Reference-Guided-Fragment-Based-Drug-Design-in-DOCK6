#!/bin/bash

set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/000.configuration.sh"

# Analysis-only settings.
export TOP_PERCENTAGES="20 40 60 100"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

"$ANALYSIS_PYTHON" -c "import numpy, pandas, scipy, matplotlib"

if [[ "${1:-}" == "heatmaps" ]]; then

    "$ANALYSIS_PYTHON" "$SCRIPT_ROOT/heatmaps.py"

else

    "$ANALYSIS_PYTHON" "$SCRIPT_ROOT/analysis.py" "$@"

fi
