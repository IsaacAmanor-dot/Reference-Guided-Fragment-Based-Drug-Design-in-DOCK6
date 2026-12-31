# Multi-System Dynamic Referencing Benchmark in DOCK6.14

I.O. Amanor

## Objective

Benchmark dynamic-reference (DRef) and whole-reference (WRef)
de novo molecular construction across 24 protein-ligand systems
using HMS, FMS and Volume Overlap.

## Experimental design

- 24 reference-specific focused fragment libraries.
- Focused and generic torsional environments combined.
- System-specific numbers of requested anchors.
- Molecular weight lower bound: 200 Da.
- Molecular weight upper bound: reference MW + 50 Da.
- Nine maximum growth layers.
- Growth and completed-molecule growth trees retained.
- 144 de novo calculations.
- 432 full-reference rescoring calculations.

Growth scoring combines Grid and the respective similarity
function. Rescoring uses similarity-only, Grid plus similarity,
and Tanimoto similarity with unit-magnitude weights.

## Execution

Run from the project root:

    source 000.configuration.sh
    bash 001.prepare.sh all
    bash 002.run.sh denovo 96
    bash 003.check_progress.sh

After de novo completion:

    bash 002.run.sh rescore 96

Each DOCK calculation is serial. Independent calculations
are dynamically assigned to workers on an exclusive HBM node.

## Analysis

Individual system and combined population analyses will use
full-reference rescoring, matched molecule identifiers and
kernel density estimation.

The combined analysis will compare up to 100 molecules per
system and method, selected by the respective similarity score.

## Directories

- zzz.scripts: Workflow programs and generated inputs.
- zzz.library: Reference-specific fragment libraries.
- zzz.results: De novo and rescoring outputs.
- zzz.analysis: Preparation and benchmarking analyses.

Generated data are excluded from version control.
