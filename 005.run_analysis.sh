#!/bin/bash

set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/000.configurations.sh"

"$ANALYSIS_PYTHON" "$SCRIPT_ROOT/analysis.py"
