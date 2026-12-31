#!/bin/bash

export ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"

export SCRIPT_ROOT="$ROOT/zzz.scripts"
export LIBRARY_ROOT="$ROOT/zzz.library"
export RESULT_ROOT="$ROOT/zzz.results"
export ANALYSIS_ROOT="$ROOT/zzz.analysis"
export INPUT_ROOT="$SCRIPT_ROOT/inputs"

# DOCK installation.
export DOCK_ROOT=/gpfs/projects/rizzo/iamanor/Collaborations/Carissa/005_DRef_with_FPS_integrated_26_12_2026/dock6_dev
export DOCK_BIN="$DOCK_ROOT/bin/dock6"
export PARAM_ROOT="$DOCK_ROOT/parameters"

export VDW_FILE="$PARAM_ROOT/vdw_de_novo.defn"
export FLEX_FILE="$PARAM_ROOT/flex.defn"
export FLEX_DRIVE="$PARAM_ROOT/flex_drive.tbl"
export PH4_FILE="$PARAM_ROOT/ph4.defn"
export CHEM_FILE="$PARAM_ROOT/chem.defn"

export ANALYSIS_PYTHON="/gpfs/home/iamanor/miniconda3/bin/python"

# Prepared receptor systems and generic torsional environment.
export SYS_ROOT="/gpfs/projects/rizzo/iamanor/Systems_and_Library_Files/002_DRef_Systems"

export GENERIC_LIBRARY_ROOT="/gpfs/projects/rizzo/iamanor/Systems_and_Library_Files/003_Libraries/DOCK_DN_Generic_Library/DOCK6.13_Library"

export GENERIC_TORENV="$GENERIC_LIBRARY_ROOT/fraglib_torenv.dat"

export SYSTEMS="1EQH 1EVE 1HWI 1HXB 1IEP 1M17 1O86 1S19 1T3R 1T46 1X70 1XMU 2GQG 2P16 2Y04 3CKZ 3IK3 4P6W 4WMZ 4XE0 5ZV2 6HLO 6ME2 7CMU"

export SCORES="HMS FMS VOL"
export METHODS="DRef WRef"

# Fragment generation.
export FRAGMENT_FREQ_CUTOFF=1
export FRAGMENT_SORT_METHOD=freq
export FRAGMENT_TRANS_ORIGIN=no

# Molecular growth.
export N_LAYERS=9
export MAX_ROOT_SIZE=25
export MAX_LAYER_SIZE=25

export MW_CUTOFF_TYPE=hard
export MW_LOWER=200
export MW_UPPER_MARGIN=50

export ROTATABLE_BONDS=10
export FORMAL_CHARGE=1
export RANDOM_SEED=0

# Growth weights.
export GROW_GRID_WEIGHT=1
export GROW_HMS_WEIGHT=10
export GROW_FMS_WEIGHT=10
export GROW_VOL_WEIGHT=-10

# HMS parameters.
export HMS_MATCH=-5
export HMS_RMSD=1

# FMS parameters.
export FMS_COMPARE=overlap
export FMS_RATE=5.0
export FMS_DIST=1.0
export FMS_PROJ=0.7071
export FMS_MAX=20

# Grid and volume overlap parameters.
export REP_RAD_SCALE=1
export ENERGY_VDW=1
export ENERGY_ES=1
export VOL_OVERLAP_METHOD=analytical

# Full-reference rescoring weights.
export RESCORE_GRID_WEIGHT=1
export RESCORE_HMS_WEIGHT=1
export RESCORE_FMS_WEIGHT=1
export RESCORE_VOL_WEIGHT=-1
export RESCORE_TAN_WEIGHT=-1

# Analysis.
export TOP_N=100
export TOP_PERCENTAGES="$(seq -s ' ' 5 5 100)"

# Slurm.
export PARTITION="hbm-1tb-long-96core"
export WALLTIME="2-00:00:00"
export ARRAY_CONCURRENCY=3
export CPUS_PER_TASK=1
export MODULE_SETUP=gcc-stack

mkdir -p \
    "$SCRIPT_ROOT" \
    "$INPUT_ROOT" \
    "$LIBRARY_ROOT" \
    "$RESULT_ROOT/slurm_logs" \
    "$ANALYSIS_ROOT/Preparation" \
    "$ANALYSIS_ROOT/Individual" \
    "$ANALYSIS_ROOT/Combined"

export COMMON_PARAMS="$(cat <<'DOCK_PARAMS'
use_database_filter no
bump_filter no
score_molecules yes
contact_score_primary no
grid_score_primary no
gist_score_primary no
DistJoin_score_primary no
multigrid_score_primary no
dock3.5_score_primary no
continuous_score_primary no
footprint_similarity_score_primary no
pharmacophore_score_primary no
hbond_score_primary no
internal_energy_score_primary no
descriptor_score_primary yes
descriptor_use_multigrid_score no
descriptor_use_continuous_score no
descriptor_use_footprint_similarity no
descriptor_use_grid_lig_efficiency no
descriptor_use_tanimoto no
descriptor_use_volume_overlap no
descriptor_use_gist no
descriptor_use_distjoin no
descriptor_use_internal_energy no
descriptor_use_dock3.5 no
atom_model all
simplex_final_min no
DOCK_PARAMS
)"

export GROWTH_PARAMS="$(cat <<'DOCK_PARAMS'
conformer_search_type denovo
dn_mode sample
dn_user_specified_anchor no
dn_bias_torsions no
dn_name_identifier denovo
dn_sampling_method graph
dn_graph_max_picks 30
dn_graph_breadth 3
dn_graph_depth 2
dn_graph_temperature 100.0
dn_bias_with_fragments no
dn_pruning_conformer_score_cutoff 5000.0
dn_pruning_conformer_score_scaling_factor 2.0
dn_pruning_clustering_cutoff 100.0
dn_remove_duplicates yes
dn_max_duplicates_per_mol 0
dn_write_pruned_duplicates no
dn_advanced_pruning yes
dn_prune_initial_sample yes
dn_sample_torsions yes
dn_prune_individual_torsions yes
dn_prune_combined_torsions yes
dn_random_root_selection no
dn_mol_wt_std_dev 35.0
dn_heur_unmatched_num 1
dn_heur_matched_rmsd 2.0
dn_max_current_aps 5
dn_max_scaffolds_per_layer 1
dn_max_successful_att_per_root 50000
dn_write_checkpoints no
dn_write_prune_dump no
dn_write_orients no
dn_write_growth_trees yes
dn_write_completed_growth_trees yes
use_internal_energy yes
internal_energy_rep_exp 12
internal_energy_cutoff 100.0
orient_ligand yes
automated_matching yes
use_fast_small_matching no
max_orientations 5
critical_points no
chemical_matching no
use_ligand_spheres no
minimize_ligand yes
minimize_anchor yes
minimize_flexible_growth yes
use_advanced_simplex_parameters no
simplex_max_cycles 1
simplex_score_converge 0.1
simplex_cycle_converge 1.0
simplex_trans_step 1.0
simplex_rot_step 0.1
simplex_tors_step 10.0
simplex_anchor_max_iterations 500
simplex_grow_max_iterations 500
simplex_grow_tors_premin_iterations 0
simplex_restraint_min no
simplex_restraint_min_torsions no
DOCK_PARAMS
)"

export RESCORE_PARAMS="$(cat <<'DOCK_PARAMS'
conformer_search_type rigid
use_internal_energy no
limit_max_ligands no
skip_molecule no
read_mol_solvation no
calculate_rmsd no
orient_ligand no
minimize_ligand no
write_mol_solvation no
write_orientations no
num_final_scored_poses 1
num_preclustered_conformers 1
score_threshold 1000000.0
rank_ligands yes
max_ranked_ligands 1000000
DOCK_PARAMS
)"
