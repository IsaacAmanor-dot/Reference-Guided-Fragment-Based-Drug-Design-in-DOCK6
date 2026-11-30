# DOCK6.14 Dynamic Referencing Benchmark

Comparison of Dynamic Referencing (DRef) and Whole Referencing
(WRef) during HMS- and FMS-guided de novo molecular design
for the 2GQG system.

All four experiments use identical focused fragment libraries,
nine automatically selected anchors from the focused library, combined torsional environment, and
molecular growth constraints.

Completed molecules undergo two full-reference rescoring
calculations without dynamic referencing or minimization:

- Similarity-only: HMS or FMS.
- Combined: Grid + HMS or Grid + FMS, with unit weights.

## Directories

- zzz.scripts: Generated DOCK inputs and analysis scripts.
- zzz.results: Molecular outputs, growth trees and logs.
- zzz.analysis: Score tables, distributions and statistics.

## Execution

Run all commands from the project root.

Initialize and generate inputs:

    source 000.config.sh
    bash 001.write_scripts.sh

Submit de novo calculations:

    bash 005.submit.sh

Monitor progress:

    bash 006.check_progress.sh

After de novo completion, run rescoring on a compute node:

    bash 003_Rescoring.sh

Run the comparative analysis:

    bash 004.run_analysis.sh

## Analysis

Similarity-only rescoring compares HMS and FMS independently
of Grid Score.

Combined rescoring compares Grid Score, Descriptor Score,
and the respective similarity score for molecules ranked
by the combined Descriptor Score.

Both analyses include percentage-based KDE plots,
equal-count selections, and summary statistics.

All experimental settings are maintained in 000.config.sh.
