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

### Multi-system analysis protocol

Analysis requires all three independent full-reference
rescoring calculations to be complete.

Molecules are joined using their unique rescoring identifiers.
Similarity, Grid, Descriptor, Tanimoto and molecular weight
are extracted from native DOCK MOL2 annotations.

Similarity-ranked and Descriptor-ranked populations are
analyzed at 20%, 40%, 60% and 100%, together with matched
top-100 selections. Tanimoto-ranked top-100 populations
are also evaluated.

Individual results are stored in:

    zzz.analysis/Individual/SYSTEM/SCORE/

Cross-system results are stored separately in:

    zzz.analysis/Combined/HMS/
    zzz.analysis/Combined/FMS/
    zzz.analysis/Combined/VOL/

Cross-system KDEs assign equal weight to contributing systems.
Matched selections contain the same number of molecules
from DRef and WRef within each system.

Positive favorable differences indicate better DRef performance
in paired system-level median comparisons.

Validate and execute analysis from the project root:

    bash 004.analysis.sh 2GQG --validate-only
    bash 004.analysis.sh 2GQG
    bash 004.analysis.sh all --validate-only
    bash 004.analysis.sh all

All figures are saved in PDF and PNG formats.
Growth trees remain available for provenance but are not
used in the comparative scoring analysis.
