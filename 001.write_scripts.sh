#!/bin/bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/000.config.sh"

[[ -x "$DOCK_BIN" ]] || {
    echo "Missing executable: $DOCK_BIN" >&2
    exit 1
}

for file in \
    "$LINKER" "$SIDECHAIN" "$TORENV" \
    "$REFERENCE" "$SPHERES" \
    "${GRID_PREFIX}.bmp" "${GRID_PREFIX}.nrg" \
    "$VDW_FILE" "$FLEX_FILE" "$FLEX_DRIVE"
do
    [[ -s "$file" ]] || {
        echo "Missing or empty file: $file" >&2
        exit 1
    }
done

# The focused scaffold library may be empty.
[[ -f "$SCAFFOLD" && -r "$SCAFFOLD" ]] || {
    echo "Missing scaffold library: $SCAFFOLD" >&2
    exit 1
}

n_scaffold=$(grep -c '^@<TRIPOS>MOLECULE' "$SCAFFOLD" || true)
n_linker=$(grep -c '^@<TRIPOS>MOLECULE' "$LINKER" || true)
n_sidechain=$(grep -c '^@<TRIPOS>MOLECULE' "$SIDECHAIN" || true)

n_fragments=$((n_scaffold + n_linker + n_sidechain))

echo "Scaffolds:       $n_scaffold"
echo "Linkers:         $n_linker"
echo "Sidechains:      $n_sidechain"
echo "Total fragments: $n_fragments"

[[ "$n_fragments" -eq "$N_ANCHORS" ]] || {
    echo "Expected $N_ANCHORS focused fragments; found $n_fragments" >&2
    exit 1
}

python3 << 'PY'
import os
from pathlib import Path

def env(key):
    return os.environ[key]

def parameters(text):
    return dict(
        line.split(maxsplit=1)
        for line in text.strip().splitlines()
        if line.strip()
    )

common = parameters("""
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
""")

common.update({
    "vdw_defn_file": env("VDW_FILE"),
    "flex_defn_file": env("FLEX_FILE"),
    "flex_drive_file": env("FLEX_DRIVE"),
})

growth = parameters("""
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
""")

growth.update({
    "dn_fraglib_scaffold_file": env("SCAFFOLD"),
    "dn_fraglib_linker_file": env("LINKER"),
    "dn_fraglib_sidechain_file": env("SIDECHAIN"),
    "dn_torenv_table": env("TORENV"),
    "dn_unique_anchors": env("N_ANCHORS"),
    "dn_max_grow_layers": env("N_LAYERS"),
    "dn_max_root_size": env("MAX_ROOT_SIZE"),
    "dn_max_layer_size": env("MAX_LAYER_SIZE"),
    "dn_mol_wt_cutoff_type": env("MW_CUTOFF_TYPE"),
    "dn_upper_constraint_mol_wt": env("MW_UPPER"),
    "dn_lower_constraint_mol_wt": env("MW_LOWER"),
    "dn_constraint_rot_bon": env("ROTATABLE_BONDS"),
    "dn_constraint_formal_charge": env("FORMAL_CHARGE"),
    "receptor_site_file": env("SPHERES"),
    "simplex_random_seed": env("RANDOM_SEED"),
})

rescore = parameters("""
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
""")

grid = {
    "descriptor_use_grid_score": "yes",
    "descriptor_grid_score_rep_rad_scale": "1",
    "descriptor_grid_score_vdw_scale": "1",
    "descriptor_grid_score_es_scale": "1",
    "descriptor_grid_score_grid_prefix": env("GRID_PREFIX"),
}

def scoring(score, stage, combined=False):
    settings = {
        "descriptor_use_hungarian": "no",
        "descriptor_use_pharmacophore_score": "no",
        "descriptor_use_grid_score": "no",
    }

    if stage == "GROW" or combined:
        settings.update(grid)
        settings["descriptor_weight_grid_score"] = (
            env(f"{stage}_GRID_WEIGHT")
        )

    if score == "HMS":
        settings.update({
            "descriptor_use_hungarian": "yes",
            "descriptor_hms_score_ref_filename": env("REFERENCE"),
            "descriptor_hms_score_matching_coeff":
                env(f"{stage}_HMS_MATCH"),
            "descriptor_hms_score_rmsd_coeff":
                env(f"{stage}_HMS_RMSD"),
            "descriptor_weight_hms_score":
                env(f"{stage}_HMS_WEIGHT"),
        })

    elif score == "FMS":
        settings.update({
            "descriptor_use_pharmacophore_score": "yes",
            "descriptor_fms_score_use_ref_mol2": "yes",
            "descriptor_fms_score_ref_mol2_filename":
                env("REFERENCE"),
            "descriptor_fms_score_write_reference_pharmacophore_mol2":
                "no",
            "descriptor_fms_score_write_reference_pharmacophore_txt":
                "no",
            "descriptor_fms_score_write_candidate_pharmacophore":
                "no",
            "descriptor_fms_score_write_matched_pharmacophore":
                "no",
            "descriptor_fms_score_compare_type":
                env("FMS_COMPARE_TYPE"),
            "descriptor_fms_score_full_match": "yes",
            "descriptor_fms_score_match_rate_weight":
                env("FMS_MATCH_RATE_WEIGHT"),
            "descriptor_fms_score_match_dist_cutoff":
                env("FMS_MATCH_DIST_CUTOFF"),
            "descriptor_fms_score_match_proj_cutoff":
                env("FMS_MATCH_PROJ_CUTOFF"),
            "descriptor_fms_score_max_score":
                env("FMS_MAX_SCORE"),
            "descriptor_weight_pharmacophore_score":
                env(f"{stage}_FMS_WEIGHT"),
        })


    elif score in ("TAN_m50", "TAN_m100"):
        # I.O. Amanor: use native fingerprint Tanimoto
        # with a negative weight for score minimization.
        settings.update({
            "descriptor_use_tanimoto": "yes",
            "descriptor_fingerprint_ref_filename":
                env("REFERENCE"),
            "descriptor_weight_fingerprint_tanimoto":
                (
                    env("GROW_TAN_WEIGHT_M50")
                    if stage == "GROW" and score == "TAN_m50"
                    else env("GROW_TAN_WEIGHT_M100")
                    if stage == "GROW"
                    else env("RESCORE_TAN_WEIGHT")
                ),
        })

    return settings

def write_input(path, settings):
    with path.open("x") as fh:
        for key, value in sorted(settings.items()):
            fh.write(f"{key:<65} {value}\n")

planned = []

for score in ("TAN_m50", "TAN_m100"):
    for method in ("DRef", "WRef"):

        scripts = Path(env("INPUT_ROOT")) / score / method
        results = Path(env("RESULT_ROOT")) / score / method

        scripts.mkdir(parents=True, exist_ok=True)
        results.mkdir(parents=True, exist_ok=True)

        prefix = "DRef_ON" if method == "DRef" else "WRef_OFF"

        dn = {
            **common,
            **growth,
            **scoring(score, "GROW"),
            "dn_use_dynamic_reference":
                "yes" if method == "DRef" else "no",
            "dn_output_prefix": prefix,
        }

        rs = {
            **common,
            **rescore,
            **scoring(score, "RESCORE"),
            "ligand_atom_file":
                str(results / f"{prefix}.completed.denovo_build.mol2"),
            "ligand_outfile_prefix":
                str(results / f"Rescored_{prefix}"),
        }

        if method == "DRef":
            dn["dynamic_reference_score_type"] = "TAN"

        rs_combined = {
            **rs,
            **scoring(score, "RESCORE", combined=True),
            "ligand_outfile_prefix":
                str(results / f"Rescored_Combined_{prefix}"),
        }

        planned.extend([
            (scripts / "dn_generic.in", dn),
            (scripts / "rescore.in", rs),
            (scripts / "rescore_combined.in", rs_combined),
        ])

for path, settings in planned:
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite {path}")

for path, settings in planned:
    write_input(path, settings)
    print(f"Generated: {path}")

print("All twelve TAN input files generated.")
PY

mkdir -p "$ANALYSIS_ROOT"

sha256sum \
    "$DOCK_BIN" \
    "$SCAFFOLD" "$LINKER" "$SIDECHAIN" \
    "$TORENV" "$REFERENCE" \
    "$SPHERES" \
    "${GRID_PREFIX}.bmp" "${GRID_PREFIX}.nrg" \
    "$VDW_FILE" "$FLEX_FILE" "$FLEX_DRIVE" \
    "$ROOT/000.config.sh" \
    > "$ANALYSIS_ROOT/input_checksums.sha256"
