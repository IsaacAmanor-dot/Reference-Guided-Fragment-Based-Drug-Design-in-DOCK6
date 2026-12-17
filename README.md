# TAN-DRef versus TAN-WRef Benchmark in DOCK6.14

I.O. Amanor — December 17, 2026

## Objective

Evaluate reference-guided de novo molecular growth using
fingerprint Tanimoto similarity for PDB 2GQG.

The experimental groups are:

- TAN/DRef: layer-specific partial-reference selection.
- TAN/WRef: fixed complete-reference scoring.

Both groups use the same receptor, focused fragment library,
nine anchors, growth constraints, and scoring weights.

## Growth scoring

Descriptor Score = Grid Score - 10 * Tanimoto

## Full-reference rescoring

Similarity-only: Descriptor Score = -1 * Tanimoto

Combined: Descriptor Score = Grid Score - Tanimoto

Both rescoring modes use the same complete ligand reference.
No dynamic referencing or minimization is used in rescoring.

## Workflow

Run from the experiment root:

    source 000.config.sh
    bash 001.write_scripts.sh
    bash 005.submit.sh
    bash 006.check_progress.sh

After de novo completion, rescore on a compute node:

    bash 003_Rescoring.sh
    bash 004.run_analysis.sh

## Analysis

DRef is blue; WRef is red.

Percentile analyses use 5, 10, ..., 100 percent of each
method's own ranked molecules.

Similarity-only data are ranked by -Tanimoto, so higher
native Tanimoto similarity receives better rank.

Combined data are ranked by Grid - Tanimoto.

Outputs include KDE plots, CSV tables, equal-count comparisons,
and summary statistics in zzz.analysis/TAN.
