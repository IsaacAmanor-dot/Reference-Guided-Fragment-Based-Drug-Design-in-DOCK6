#!/bin/bash

export ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"

export SCRIPT_ROOT="${ROOT}/zzz.scripts"
export RESULT_ROOT="${ROOT}/zzz.results"
export ANALYSIS_ROOT="${ROOT}/zzz.analysis"
export INPUT_ROOT="${SCRIPT_ROOT}"
export LOG_ROOT="${RESULT_ROOT}/slurm_logs"

export DOCK_ROOT="/gpfs/projects/rizzo/iamanor/Collaborations/Carissa/002_Dref_Isolated_6.14_version/dock6_dev"
export DOCK_BIN="${DOCK_ROOT}/bin/dock6"
export PARAM_ROOT="${DOCK_ROOT}/parameters"

export FRAG_ROOT="/gpfs/projects/rizzo/iamanor/Collaborations/Carissa/2GQG_Fragment_Library"
export SYS_ROOT="/gpfs/projects/rizzo/iamanor/Systems_and_Library_Files/001_Systems_Files/002_DRef_Systems/2GQG"

# Focused fragment libraries.
export SCAFFOLD="${FRAG_ROOT}/2GQG_lig_fraglib_scaffold.mol2"
export LINKER="${FRAG_ROOT}/2GQG_lig_fraglib_linker.mol2"
export SIDECHAIN="${FRAG_ROOT}/2GQG_lig_fraglib_sidechain.mol2"

export ANCHOR="${ANCHOR:-}"
export TORENV="${FRAG_ROOT}/2GQG_combined_fraglib_torsion.dat"

# Receptor and reference.
export REFERENCE="${SYS_ROOT}/2GQG.lig.am1bcc.mol2"
export SPHERES="${SYS_ROOT}/2GQG.rec.clust.close.sph"
export GRID_PREFIX="${SYS_ROOT}/2GQG.rec"

export VDW_FILE="${PARAM_ROOT}/vdw_de_novo.defn"
export FLEX_FILE="${PARAM_ROOT}/flex.defn"
export FLEX_DRIVE="${PARAM_ROOT}/flex_drive.tbl"

# Growth parameters.
export N_ANCHORS=9
export N_LAYERS=9
export MAX_ROOT_SIZE=25
export MAX_LAYER_SIZE=25

export MW_CUTOFF_TYPE="hard"
export MW_LOWER=300
export MW_UPPER=500
export ROTATABLE_BONDS=10
export FORMAL_CHARGE=1

# Growth scoring.
export GROW_GRID_WEIGHT=1
export GROW_HMS_WEIGHT=10
export GROW_FMS_WEIGHT=10

export GROW_HMS_MATCH=-5
export GROW_HMS_RMSD=10

# Full-reference rescoring.
export RESCORE_HMS_MATCH=-5
export RESCORE_HMS_RMSD=1

export RESCORE_GRID_WEIGHT=1
export RESCORE_HMS_WEIGHT=1
export RESCORE_FMS_WEIGHT=1

# FMS parameters.
export FMS_COMPARE_TYPE="overlap"
export FMS_MATCH_RATE_WEIGHT=5.0
export FMS_MATCH_DIST_CUTOFF=1.0
export FMS_MATCH_PROJ_CUTOFF=0.7071
export FMS_MAX_SCORE=20

# Analysis.
export RANDOM_SEED=0
export TOP_PERCENTAGES="1 5 10 20 25 50 100"
export N_TOP=50

# SLURM configuration.
export PARTITION="rn-long-40core"
export WALLTIME="4-00:00:00"
export MODULE_SETUP="gcc-stack"

SCORES=(HMS FMS)
METHODS=(DRef WRef)
CASES=(HMS/DRef HMS/WRef FMS/DRef FMS/WRef)

initialize_directories() {

    mkdir -p \
        "$SCRIPT_ROOT" \
        "$RESULT_ROOT" \
        "$ANALYSIS_ROOT" \
        "$LOG_ROOT" || return 1

    local score method

    for score in "${SCORES[@]}"; do

        for method in "${METHODS[@]}"; do

            mkdir -p \
                "$SCRIPT_ROOT/$score/$method" \
                "$RESULT_ROOT/$score/$method" || return 1

        done

        local mode metric

        for mode in Similarity Combined; do

            mkdir -p \
                "$ANALYSIS_ROOT/$score/$mode/data" \
                "$ANALYSIS_ROOT/$score/$mode/figures" \
                "$ANALYSIS_ROOT/$score/$mode/statistics" || return 1

        done

        for metric in Grid_Score Descriptor_Score "${score}_Score"; do

            mkdir -p \
                "$ANALYSIS_ROOT/$score/Combined/figures/$metric" || return 1

        done

    done
}

initialize_directories || {
    echo "Failed to initialize project directories." >&2
    return 1 2>/dev/null || exit 1
}
