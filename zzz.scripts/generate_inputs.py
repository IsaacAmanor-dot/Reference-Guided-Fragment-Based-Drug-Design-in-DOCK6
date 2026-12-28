import os
import hashlib
import json
from pathlib import Path

def env(key):
    return os.environ[key]

def parameters(key):
    pairs = [
        line.split(maxsplit=1)
        for line in env(key).splitlines()
        if line.strip()
    ]

    result = dict(pairs)

    if len(result) != len(pairs):
        raise ValueError(f"Duplicate parameters in {key}")

    return result

def resolve(path):
    return Path(path).expanduser().resolve()

def require(path, empty=False):
    if (
        not path.is_file()
        or not os.access(path, os.R_OK)
        or (not empty and not path.stat().st_size)
    ):
        raise SystemExit(f"Invalid input file: {path}")

    return path

def count_molecules(path):
    with path.open() as handle:
        return sum(
            line.strip() == "@<TRIPOS>MOLECULE"
            for line in handle
        )

root = resolve(env("ROOT"))
scripts = resolve(env("SCRIPT_ROOT"))
results = resolve(env("RESULT_ROOT"))
inputs = resolve(env("INPUT_ROOT"))
analysis = resolve(env("ANALYSIS_ROOT"))

scores = env("SCORES").split()

valid = (
    "HMS", "FMS", "TAN", "VOS",
    "FPS_Cartesian", "FPS_Multigrid",
)

if (
    not scores
    or len(set(scores)) != len(scores)
    or not set(scores) <= set(valid)
):
    raise SystemExit("Invalid scoring-function selection.")

required = {}

for key in (
    "DOCK_BIN", "SCAFFOLD", "LINKER", "SIDECHAIN",
    "TORENV", "REFERENCE", "SPHERES",
    "VDW_FILE", "FLEX_FILE", "FLEX_DRIVE",
):
    required[key] = require(
        resolve(env(key)),
        empty=(key == "SCAFFOLD"),
    )

if not os.access(required["DOCK_BIN"], os.X_OK):
    raise SystemExit("DOCK6 executable is not executable.")

for suffix in (".bmp", ".nrg"):
    required["GRID" + suffix] = require(
        resolve(env("GRID_PREFIX") + suffix)
    )

if "FMS" in scores:
    required["PH4_FILE"] = require(resolve(env("PH4_FILE")))

if "VOS" in scores:
    required["CHEM_FILE"] = require(resolve(env("CHEM_FILE")))

if "FPS_Cartesian" in scores:
    required["RECEPTOR"] = require(resolve(env("RECEPTOR")))

mg = []

if "FPS_Multigrid" in scores:

    from generate_multigrids import validate_cached

    mg = validate_cached()

    for index, prefix in enumerate(mg):

        for suffix in (".bmp", ".nrg"):

            required[f"MG_{index}{suffix}"] = require(
                Path(str(prefix) + suffix)
            )

if env("FPS_COMPARE") not in ("Euclidean", "Pearson"):
    raise SystemExit("Unsupported FPS comparison type.")

if env("FPS_NORMALIZE") not in ("yes", "no"):
    raise SystemExit("Invalid FPS_NORMALIZE setting.")

for key in ("FPS_VDW", "FPS_ES", "FPS_HB"):
    if int(env(key)) < 0:
        raise SystemExit(f"{key} must be nonnegative.")

if int(env("FPS_VDW")) + int(env("FPS_ES")) <= 0:
    raise SystemExit("At least one vdW/ES FPS coefficient is required.")

# Automatically determine the seeded anchor population.
anchors = 0

for key in ("SCAFFOLD", "LINKER", "SIDECHAIN"):
    number = count_molecules(required[key])
    anchors += number
    print(f"{key:12s}: {number}")

if anchors == 0:
    raise SystemExit("No focused fragments were found.")

print(f"Automatically selected anchors: {anchors}")

common = parameters("COMMON_PARAMS")
growth = parameters("GROWTH_PARAMS")
rescore = parameters("RESCORE_PARAMS")

common.update({
    "vdw_defn_file": str(required["VDW_FILE"]),
    "flex_defn_file": str(required["FLEX_FILE"]),
    "flex_drive_file": str(required["FLEX_DRIVE"]),
})

growth.update({
    "dn_fraglib_scaffold_file": str(required["SCAFFOLD"]),
    "dn_fraglib_linker_file": str(required["LINKER"]),
    "dn_fraglib_sidechain_file": str(required["SIDECHAIN"]),
    "dn_torenv_table": str(required["TORENV"]),
    "dn_unique_anchors": str(anchors),
    "dn_max_grow_layers": env("N_LAYERS"),
    "dn_max_root_size": env("MAX_ROOT_SIZE"),
    "dn_max_layer_size": env("MAX_LAYER_SIZE"),
    "dn_mol_wt_cutoff_type": env("MW_CUTOFF_TYPE"),
    "dn_upper_constraint_mol_wt": env("MW_UPPER"),
    "dn_lower_constraint_mol_wt": env("MW_LOWER"),
    "dn_constraint_rot_bon": env("ROTATABLE_BONDS"),
    "dn_constraint_formal_charge": env("FORMAL_CHARGE"),
    "receptor_site_file": str(required["SPHERES"]),
    "simplex_random_seed": env("RANDOM_SEED"),
})

def scoring(score, stage):

    combined = stage != "Similarity"
    grow = stage == "Growth"
    weight = "GROW" if grow else "RESCORE"

    settings = {
        "descriptor_use_" + key: "no"
        for key in (
            "grid_score",
            "multigrid_score",
            "continuous_score",
            "footprint_similarity",
            "hungarian",
            "pharmacophore_score",
            "tanimoto",
            "volume_overlap",
        )
    }

    def add(**kwargs):
        settings.update({
            key: str(value)
            for key, value in kwargs.items()
        })

    reference = str(required["REFERENCE"])

    if not score.startswith("FPS") and combined:

        add(
            descriptor_use_grid_score="yes",
            descriptor_grid_score_rep_rad_scale=env("REP_RAD_SCALE"),
            descriptor_grid_score_vdw_scale=env("ENERGY_VDW"),
            descriptor_grid_score_es_scale=env("ENERGY_ES"),
            descriptor_grid_score_grid_prefix=str(
                resolve(env("GRID_PREFIX"))
            ),
            descriptor_weight_grid_score=env(weight + "_GRID_WEIGHT"),
        )

    if score == "HMS":

        add(
            descriptor_use_hungarian="yes",
            descriptor_hms_score_ref_filename=reference,
            descriptor_hms_score_matching_coeff=env("HMS_MATCH"),
            descriptor_hms_score_rmsd_coeff=env("HMS_RMSD"),
            descriptor_weight_hms_score=env(weight + "_HMS_WEIGHT"),
        )

    elif score == "FMS":

        add(
            descriptor_use_pharmacophore_score="yes",
            pharmacophore_defn_file=str(required["PH4_FILE"]),
            descriptor_fms_score_use_ref_mol2="yes",
            descriptor_fms_score_ref_mol2_filename=reference,
            descriptor_fms_score_compare_type=env("FMS_COMPARE"),
            descriptor_fms_score_full_match="yes",
            descriptor_fms_score_match_rate_weight=env("FMS_RATE"),
            descriptor_fms_score_match_dist_cutoff=env("FMS_DIST"),
            descriptor_fms_score_match_proj_cutoff=env("FMS_PROJ"),
            descriptor_fms_score_max_score=env("FMS_MAX"),
            descriptor_weight_pharmacophore_score=env(
                weight + "_FMS_WEIGHT"
            ),
        )

        for key in (
            "reference_pharmacophore_mol2",
            "reference_pharmacophore_txt",
            "candidate_pharmacophore",
            "matched_pharmacophore",
        ):
            settings["descriptor_fms_score_write_" + key] = "no"

    elif score == "TAN":

        add(
            descriptor_use_tanimoto="yes",
            descriptor_fingerprint_ref_filename=reference,
            descriptor_weight_fingerprint_tanimoto=env(
                weight + "_TAN_WEIGHT"
            ),
        )

    elif score == "VOS":

        add(
            descriptor_use_volume_overlap="yes",
            chem_defn_file=str(required["CHEM_FILE"]),
            descriptor_volume_score_reference_mol2_filename=reference,
            descriptor_volume_score_overlap_compute_method="analytical",
            descriptor_weight_volume_overlap_score=env(
                weight + "_VOS_WEIGHT"
            ),
        )

    elif score == "FPS_Cartesian":

        # I.O. Amanor: use native Cartesian footprint scoring.
        # Combined scoring uses continuous receptor energy.

        pearson = env("FPS_COMPARE") == "Pearson"
        sign = -1 if pearson else 1

        add(
            descriptor_use_footprint_similarity="yes",
            descriptor_weight_fps_score=(
                env("GROW_FPS_CART_WEIGHT") if grow else 1
            ),
        )

        fps = {
            "use_footprint_reference_mol2": "yes",
            "footprint_reference_mol2_filename": reference,
            "foot_compare_type": env("FPS_COMPARE"),
            "foot_comp_all_residue": "yes",
            "receptor_filename": str(required["RECEPTOR"]),
            "vdw_att_exp": env("ATT_EXP"),
            "vdw_rep_exp": env("REP_EXP"),
            "vdw_rep_rad_scale": env("REP_RAD_SCALE"),
            "use_distance_dependent_dielectric": env("USE_DDD"),
            "dielectric": env("DIEL"),
            "vdw_fp_scale": sign * int(env("FPS_VDW")) if grow else sign,
            "es_fp_scale": sign * int(env("FPS_ES")) if grow else sign,
            "hb_fp_scale": sign * int(env("FPS_HB")) if grow else 0,
        }

        if not pearson:
            fps["normalize_foot"] = env("FPS_NORMALIZE")

        settings.update({
            "descriptor_fps_score_" + key: str(value)
            for key, value in fps.items()
        })

        if combined:

            add(
                descriptor_use_continuous_score="yes",
                descriptor_cont_score_rec_filename=str(required["RECEPTOR"]),
                descriptor_cont_score_att_exp=env("ATT_EXP"),
                descriptor_cont_score_rep_exp=env("REP_EXP"),
                descriptor_cont_score_rep_rad_scale=env("REP_RAD_SCALE"),
                descriptor_cont_score_use_dist_dep_dielectric=env("USE_DDD"),
                descriptor_cont_score_dielectric=env("DIEL"),
                descriptor_cont_score_vdw_scale=env("ENERGY_VDW"),
                descriptor_cont_score_es_scale=env("ENERGY_ES"),
                descriptor_weight_cont_score=env(weight + "_GRID_WEIGHT"),
            )

    elif score == "FPS_Multigrid":

        # I.O. Amanor: use the native multigrid footprint.
        # Component grids are distinct from the whole-receptor grid.

        pearson = env("FPS_COMPARE") == "Pearson"
        sign = -1 if pearson else 1

        add(
            descriptor_use_multigrid_score="yes",
            descriptor_weight_multigrid_score=1,
        )

        fps = {
            "rep_rad_scale": env("REP_RAD_SCALE"),
            "vdw_scale": env("ENERGY_VDW") if combined else 0,
            "es_scale": env("ENERGY_ES") if combined else 0,
            "number_of_grids": len(mg),
            "type": "fp_mol",
            "footprint_ref": reference,
            "foot_compare_type": env("FPS_COMPARE"),
        }

        if not pearson:
            fps["normalize_foot"] = env("FPS_NORMALIZE")

        mode = (
            "cor" if pearson else
            "norm" if env("FPS_NORMALIZE") == "yes" else
            "euc"
        )

        factor = float(env("GROW_FPS_MG_WEIGHT")) if grow else 1

        for component in ("vdw", "es"):

            scale = (
                int(env("FPS_" + component.upper()))
                if grow else 1
            )

            fps[f"{component}_{mode}_scale"] = (
                sign * factor * scale
            )

        for index, prefix in enumerate(mg):
            fps[f"grid_prefix{index}"] = str(prefix)

        settings.update({
            "descriptor_multigrid_score_" + key: str(value)
            for key, value in fps.items()
        })

    return settings


planned = {}

for score in scores:

    for method in ("DRef", "WRef"):

        directory = results / method / score
        prefix = "DRef_ON" if method == "DRef" else "WRef_OFF"

        dn = {
            **common,
            **growth,
            **scoring(score, "Growth"),
            "dn_use_dynamic_reference": (
                "yes" if method == "DRef" else "no"
            ),
            "dn_output_prefix": prefix,
        }

        if method == "DRef":

            dn["dynamic_reference_score_type"] = (
                "FPS" if score.startswith("FPS") else score
            )

        planned[directory / "dn_generic.in"] = dn

        for stage in ("Similarity", "Combined"):

            destination = directory / "Rescore" / stage

            planned[destination / "rescore.in"] = {
                **common,
                **rescore,
                **scoring(score, stage),
                "ligand_atom_file": str(
                    directory / f"{prefix}.completed.denovo_build.mol2"
                ),
                "ligand_outfile_prefix": "Rescored",
            }

rendered = {
    path: "".join(
        f"{key:<65} {value}\n"
        for key, value in settings.items()
    )
    for path, settings in planned.items()
}

# Prevent accidental overwriting of existing experiment inputs.
for path, content in rendered.items():
    if path.exists() and path.read_text() != content:
        raise SystemExit(
            f"Refusing to overwrite different input: {path}"
        )

for path, content in rendered.items():

    path.parent.mkdir(parents=True, exist_ok=True)

    if not path.exists():
        path.write_text(content)

    print(f"Validated: {path.relative_to(root)}")

# Retain links to the exact source files without copying large grids.
inputs.mkdir(parents=True, exist_ok=True)

for key, path in required.items():
    if key.startswith("MG_"):
        continue

    target = inputs / key / path.name
    target.parent.mkdir(parents=True, exist_ok=True)

    if target.is_symlink():

        if target.resolve() != path:
            raise SystemExit(f"Conflicting input link: {target}")

    elif target.exists():

        raise SystemExit(f"Existing regular file: {target}")

    else:

        target.symlink_to(
            os.path.relpath(path, target.parent)
        )

analysis.mkdir(parents=True, exist_ok=True)

(scripts / "cases.txt").write_text(
    "\n".join(scores) + "\n"
)

def sha256(path):

    digest = hashlib.sha256()

    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)

    return digest.hexdigest()

paths = list(dict.fromkeys([
    *required.values(),
    root / "000.configurations.sh",
    *rendered,
]))

(analysis / "input_checksums.sha256").write_text(
    "".join(
        f"{sha256(path)}  {path}\n"
        for path in paths
    )
)

(analysis / "configuration.json").write_text(
    json.dumps({
        "system": env("SYSTEM"),
        "scores": scores,
        "anchors": anchors,
        "layers": int(env("N_LAYERS")),
        "binary_sha256": sha256(required["DOCK_BIN"]),
        "fps_comparison": env("FPS_COMPARE"),
    }, indent=2) + "\n"
)

print(f"\nValidated {len(planned)} native DOCK6 input files.")
