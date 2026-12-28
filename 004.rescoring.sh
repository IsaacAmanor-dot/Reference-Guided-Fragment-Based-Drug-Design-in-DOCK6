#!/bin/bash

set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/000.configurations.sh"

module purge
unset LD_LIBRARY_PATH
hash -r
module load "$MODULE_SETUP"

failed=0

while read -r score; do

    for method in DRef WRef; do

        if ! bash "$SCRIPT_ROOT/run_case.sh" \
            "$method" "$score" rescore
        then
            failed=1
        fi

    done

done < "$SCRIPT_ROOT/cases.txt"

exit "$failed"
