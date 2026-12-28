# DOCK6 Dynamic Referencing Benchmark

This workflow benchmarks dynamic-reference and whole-reference
de novo molecular construction using the same receptor system,
focused fragment libraries, combined torsional environment,
and molecular growth settings.

## Scoring functions

- Hungarian Matching Similarity (HMS)
- Pharmacophore Matching Similarity (FMS)
- Tanimoto Similarity (TAN)
- Volume Overlap Score (VOS)
- Cartesian Footprint Similarity (FPS)
- Multigrid Footprint Similarity (FPS)

The focused fragment library is counted automatically to
determine the number of seeded anchors.

The Cartesian FPS configuration uses native continuous
receptor interaction energy. The multigrid configuration
uses native multigrid interaction energy and footprint scoring.

## Execution

All experimental settings are defined in 000.configurations.sh.

    bash 001.generate_multigrids.sh
    # Wait for successful multigrid generation.
    bash 002.setup.sh
    bash 003.submit.sh
    bash 006.check_progress.sh
    bash 005.run_analysis.sh

Each Slurm array task executes DRef and WRef for one scoring
variant, followed by full-reference rescoring.

Only one array task is active at a time by default.

FPS Multigrid uses a validated 20-component grid cache.

To execute the other five variants before preparing those grids:

    SCORES="HMS FMS TAN VOS FPS_Cartesian" bash 002.setup.sh

## Output

Generated inputs, completed molecules, growth trees,
partial references, and rescoring results are stored under:

    zzz.results/{DRef,WRef}/<scoring_function>/

Analysis results are stored under zzz.analysis.

Similarity-only analysis ranks molecules using the native
similarity metric. Combined analysis ranks molecules using
the descriptor score.

Top-molecule and percentile KDE distributions are produced
for both methods. Input checksums preserve experiment provenance.

Generated results are excluded from Git version control.


## Multigrid preparation

Multigrid preparation adapts the existing workflow from
Mult-Grid-Generation-in-Dock6 and FPS-Islands-Clustering-Experiments.

One grid per receptor residue is generated using the native DOCK6
multigrid utilities. The final remainder includes exactly one residue.

Grid geometry matches the existing whole-receptor grid. Energy
exponents and dielectric settings follow the Cartesian FPS
configuration. Every grid pair is validated and checksummed before
publication.

Run 001.generate_multigrids.sh and wait for successful completion
before running 002.setup.sh.

Grid prefixes and component counts are identified automatically.

Both DRef and WRef share the same generated multigrid files.

The multigrid cache uses 19 reference-ranked residues and one remainder grid.
