#!/bin/bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/000.config.sh"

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

python3 -c "import numpy, scipy, matplotlib"

echo "Running independent similarity analysis"

python3 "$SCRIPT_ROOT/analysis.py"

echo "Running combined rescoring analysis"

python3 "$SCRIPT_ROOT/analysis_combined.py"

echo "All analyses completed."
