#!/bin/bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/000.config.sh"

# I.O. Amanor: verified Python with NumPy,
# SciPy and Matplotlib for TAN analysis.
ANALYSIS_PYTHON="${ANALYSIS_PYTHON:-/gpfs/home/iamanor/miniconda3/bin/python}"

[[ -x "$ANALYSIS_PYTHON" ]] || {
    echo "Python executable not found: $ANALYSIS_PYTHON" >&2
    exit 1
}

"$ANALYSIS_PYTHON" -c \
    "import numpy, scipy, matplotlib"

for case_name in "${CASES[@]}"; do
    for marker in \
        .rescore_similarity.done \
        .rescore_combined.done \
        .rescore.done
    do
        [[ -f "$RESULT_ROOT/$case_name/$marker" ]] || {
            echo "Incomplete rescoring: $case_name/$marker" >&2
            exit 1
        }
    done
done

echo "========================================"
echo "TAN similarity-only analysis"
echo "========================================"

"$ANALYSIS_PYTHON" "$SCRIPT_ROOT/analysis.py"

echo "========================================"
echo "TAN combined-score analysis"
echo "========================================"

"$ANALYSIS_PYTHON" "$SCRIPT_ROOT/analysis_combined.py"

echo "All TAN analyses completed."
