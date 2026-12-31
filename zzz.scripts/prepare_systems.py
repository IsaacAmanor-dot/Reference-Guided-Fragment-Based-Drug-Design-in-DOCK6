import os
import sys
import csv
import re
import math
import json
import hashlib
import tempfile
import subprocess

from pathlib import Path
from collections import Counter
from decimal import Decimal
from functools import lru_cache

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def env(key):
    return os.environ[key]


ROOT = Path(env("ROOT"))
SCRIPT_ROOT = Path(env("SCRIPT_ROOT"))
INPUT_ROOT = Path(env("INPUT_ROOT"))
LIBRARY_ROOT = Path(env("LIBRARY_ROOT"))
RESULT_ROOT = Path(env("RESULT_ROOT"))
ANALYSIS_ROOT = Path(env("ANALYSIS_ROOT"))
SYS_ROOT = Path(env("SYS_ROOT"))

SYSTEMS = env("SYSTEMS").split()
SCORES = env("SCORES").split()
METHODS = env("METHODS").split()

GENERIC_TORENV = Path(env("GENERIC_TORENV"))
DOCK_BIN = Path(env("DOCK_BIN"))

PARAM_FILES = {
    key: Path(env(key))
    for key in (
        "VDW_FILE", "FLEX_FILE", "FLEX_DRIVE",
        "PH4_FILE", "CHEM_FILE",
    )
}


def require(path, allow_empty=False):
    if not path.is_file():
        raise RuntimeError(f"Missing file: {path}")

    if not allow_empty and path.stat().st_size == 0:
        raise RuntimeError(f"Empty file: {path}")

    return path


@lru_cache(maxsize=None)
def sha256(path):
    digest = hashlib.sha256()

    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1048576), b""):
            digest.update(block)

    return digest.hexdigest()


def count_molecules(path):
    require(path, allow_empty=True)

    with path.open() as handle:
        return sum(
            line.strip() == "@<TRIPOS>MOLECULE"
            for line in handle
        )


def parameters(key):
    pairs = [
        line.split(maxsplit=1)
        for line in env(key).splitlines()
        if line.strip()
    ]

    result = dict(pairs)

    if len(result) != len(pairs):
        raise RuntimeError(f"Duplicate settings in {key}")

    return result


def write_exact(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)

    if path.exists():
        if path.read_text() != content:
            raise RuntimeError(
                f"Refusing to overwrite different file: {path}"
            )
        return

    with path.open("x") as handle:
        handle.write(content)


def write_input(path, settings):
    content = "".join(
        f"{key:<65} {value}\n"
        for key, value in settings.items()
    )

    write_exact(path, content)


def run_dock(directory, input_name, output_name):
    output = directory / f"{output_name}.dockout"
    logfile = directory / f"{output_name}.stdout.log"

    with logfile.open("w") as handle:
        subprocess.run(
            [
                str(DOCK_BIN),
                "-i", input_name,
                "-o", output.name,
            ],
            cwd=directory,
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=True,
        )

    text = output.read_text() + logfile.read_text()

    if "Total elapsed time:" not in text:
        raise RuntimeError(
            f"DOCK did not finish normally: {logfile}"
        )


COMMON = parameters("COMMON_PARAMS")
GROWTH = parameters("GROWTH_PARAMS")
RESCORE = parameters("RESCORE_PARAMS")

COMMON.update({
    "vdw_defn_file": env("VDW_FILE"),
    "flex_defn_file": env("FLEX_FILE"),
    "flex_drive_file": env("FLEX_DRIVE"),
})


def system_files(system):
    directory = SYS_ROOT / system

    files = {
        "reference": directory / f"{system}.lig.am1bcc.mol2",
        "receptor": directory / f"{system}.rec.clean.mol2",
        "spheres": directory / f"{system}.rec.clust.close.sph",
        "bmp": directory / f"{system}.rec.bmp",
        "nrg": directory / f"{system}.rec.nrg",
    }

    for path in files.values():
        require(path)

    if count_molecules(files["reference"]) != 1:
        raise RuntimeError(
            f"Expected one reference molecule: {system}"
        )

    files["grid_prefix"] = directory / f"{system}.rec"

    return files


def scoring(score, stage, files):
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

    reference = str(files["reference"])

    if stage in ("Growth", "Combined", "Reference"):
        settings.update({
            "descriptor_use_grid_score": "yes",
            "descriptor_grid_score_rep_rad_scale":
                env("REP_RAD_SCALE"),
            "descriptor_grid_score_vdw_scale":
                env("ENERGY_VDW"),
            "descriptor_grid_score_es_scale":
                env("ENERGY_ES"),
            "descriptor_grid_score_grid_prefix":
                str(files["grid_prefix"]),
            "descriptor_weight_grid_score":
                env(weight + "_GRID_WEIGHT"),
        })

    if score == "HMS":
        settings.update({
            "descriptor_use_hungarian": "yes",
            "descriptor_hms_score_ref_filename": reference,
            "descriptor_hms_score_matching_coeff":
                env("HMS_MATCH"),
            "descriptor_hms_score_rmsd_coeff":
                env("HMS_RMSD"),
            "descriptor_weight_hms_score":
                env(weight + "_HMS_WEIGHT"),
        })

    elif score == "FMS":
        settings.update({
            "descriptor_use_pharmacophore_score": "yes",
            "pharmacophore_defn_file": env("PH4_FILE"),
            "descriptor_fms_score_use_ref_mol2": "yes",
            "descriptor_fms_score_ref_mol2_filename":
                reference,
            "descriptor_fms_score_compare_type":
                env("FMS_COMPARE"),
            "descriptor_fms_score_full_match": "yes",
            "descriptor_fms_score_match_rate_weight":
                env("FMS_RATE"),
            "descriptor_fms_score_match_dist_cutoff":
                env("FMS_DIST"),
            "descriptor_fms_score_match_proj_cutoff":
                env("FMS_PROJ"),
            "descriptor_fms_score_max_score":
                env("FMS_MAX"),
            "descriptor_weight_pharmacophore_score":
                env(weight + "_FMS_WEIGHT"),
        })

        for key in (
            "reference_pharmacophore_mol2",
            "reference_pharmacophore_txt",
            "candidate_pharmacophore",
            "matched_pharmacophore",
        ):
            settings["descriptor_fms_score_write_" + key] = "no"

    elif score == "VOL":
        settings.update({
            "descriptor_use_volume_overlap": "yes",
            "chem_defn_file": env("CHEM_FILE"),
            "descriptor_volume_score_reference_mol2_filename":
                reference,
            "descriptor_volume_score_overlap_compute_method":
                env("VOL_OVERLAP_METHOD"),
            "descriptor_weight_volume_overlap_score":
                env(weight + "_VOL_WEIGHT"),
        })

    elif score == "TAN":
        settings.update({
            "descriptor_use_tanimoto": "yes",
            "descriptor_fingerprint_ref_filename": reference,
            "descriptor_weight_fingerprint_tanimoto":
                env("RESCORE_TAN_WEIGHT"),
        })

    elif score is not None:
        raise RuntimeError(f"Unsupported score: {score}")

    return settings


def read_torsions(path):
    records = Counter()

    with path.open() as handle:
        for number, line in enumerate(handle, 1):
            line = line.strip()

            if not line:
                continue

            fields = line.split("-")

            if len(fields) != 3:
                raise RuntimeError(
                    f"Invalid torsion record: {path}:{number}"
                )

            origin, target, frequency = fields

            if not origin or not target:
                raise RuntimeError(
                    f"Missing torsion environment: {path}:{number}"
                )

            if not frequency.isdigit() or int(frequency) < 1:
                raise RuntimeError(
                    f"Invalid torsion frequency: {path}:{number}"
                )

            records[(origin, target)] += int(frequency)

    return records


def merge_torsions(focused, generic, output):
    focused_records = read_torsions(focused)
    generic_records = read_torsions(generic)

    if not generic_records:
        raise RuntimeError("Generic torsion table is empty.")

    combined = focused_records + generic_records

    with output.open("x") as handle:
        for (origin, target), frequency in sorted(combined.items()):
            handle.write(
                f"{origin}-{target}-{frequency}\n"
            )

    if sum(combined.values()) != (
        sum(focused_records.values())
        + sum(generic_records.values())
    ):
        raise RuntimeError("Torsion frequency conservation failed.")

    return {
        "Focused_Torsion_Pairs": len(focused_records),
        "Generic_Torsion_Pairs": len(generic_records),
        "Shared_Torsion_Pairs": len(
            focused_records.keys() & generic_records.keys()
        ),
        "Combined_Torsion_Pairs": len(combined),
    }


def reference_weight(path):
    if count_molecules(path) != 1:
        raise RuntimeError(
            f"Expected one scored reference: {path}"
        )

    matches = re.findall(
        r"(?m)^\s*#{3,}\s*Molecular_Weight:\s*(\S+)",
        path.read_text()
    )

    if len(matches) != 1:
        raise RuntimeError(
            f"Cannot determine reference molecular weight: {path}"
        )

    mw = Decimal(matches[0])

    if not mw.is_finite() or mw <= 0:
        raise RuntimeError(f"Invalid molecular weight: {mw}")

    return mw


def generate_fragment_library(system, files, directory):
    settings = {
        "conformer_search_type": "flex",
        "write_fragment_libraries": "yes",
        "fragment_library_prefix": system,
        "fragment_library_freq_cutoff":
            env("FRAGMENT_FREQ_CUTOFF"),
        "fragment_library_sort_method":
            env("FRAGMENT_SORT_METHOD"),
        "fragment_library_trans_origin":
            env("FRAGMENT_TRANS_ORIGIN"),
        "use_internal_energy": "no",
        "ligand_atom_file": str(files["reference"]),
        "limit_max_ligands": "no",
        "skip_molecule": "no",
        "read_mol_solvation": "no",
        "calculate_rmsd": "no",
        "use_database_filter": "no",
        "orient_ligand": "no",
        "bump_filter": "no",
        "score_molecules": "no",
        "atom_model": "all",
        "vdw_defn_file": env("VDW_FILE"),
        "flex_defn_file": env("FLEX_FILE"),
        "flex_drive_file": env("FLEX_DRIVE"),
        "ligand_outfile_prefix": f"{system}_fraglib",
        "write_mol_solvation": "no",
        "write_orientations": "no",
        "num_final_scored_poses": "1",
        "num_preclustered_conformers": "1",
        "score_threshold": "100.0",
        "rank_ligands": "no",
    }

    write_input(
        directory / "generate_fraglib.in",
        settings
    )

    run_dock(
        directory,
        "generate_fraglib.in",
        "generate_fraglib"
    )

    counts = {}

    for kind in ("scaffold", "linker", "sidechain"):
        path = directory / f"{system}_{kind}.mol2"
        counts[kind] = count_molecules(path)

    if sum(counts.values()) < 1:
        raise RuntimeError(f"No growth fragments: {system}")

    focused = directory / f"{system}_torenv.dat"
    require(focused, allow_empty=True)

    focused_target = directory / f"{system}_focused_torsion.dat"
    focused.rename(focused_target)

    combined_target = directory / f"{system}_combined_torsion.dat"

    torsion_stats = merge_torsions(
        focused_target,
        GENERIC_TORENV,
        combined_target
    )

    return counts, torsion_stats


def prepare_system(system, files):
    destination = LIBRARY_ROOT / system

    source_paths = [
        DOCK_BIN,
        ROOT / "000.configuration.sh",
        SCRIPT_ROOT / "prepare_systems.py",
        GENERIC_TORENV,
        *PARAM_FILES.values(),
        *[
            path for key, path in files.items()
            if key != "grid_prefix"
        ],
    ]

    source_hashes = {
        str(path): sha256(path)
        for path in source_paths
    }

    if destination.exists():
        manifest = require(
            destination / "preparation.json"
        )

        saved = json.loads(manifest.read_text())

        if saved["Source_SHA256"] != source_hashes:
            raise RuntimeError(
                f"Preparation inputs changed: {system}"
            )

        for name, digest in saved["Output_SHA256"].items():
            path = require(
                destination / name,
                allow_empty=True
            )

            if sha256(path) != digest:
                raise RuntimeError(
                    f"Prepared file changed: {path}"
                )

        print(f"Reusing validated preparation: {system}")
        return saved["Statistics"]

    directory = Path(tempfile.mkdtemp(
        prefix=f".{system}.prepare.",
        dir=LIBRARY_ROOT
    ))

    print(f"Preparing: {system}", flush=True)

    counts, torsions = generate_fragment_library(
        system, files, directory
    )

    reference_input = {
        **COMMON,
        **RESCORE,
        **scoring(None, "Reference", files),
        "ligand_atom_file": str(files["reference"]),
        "ligand_outfile_prefix": "Reference",
    }

    write_input(
        directory / "reference_score.in",
        reference_input
    )

    run_dock(
        directory,
        "reference_score.in",
        "reference_score"
    )

    mw = reference_weight(
        directory / "Reference_ranked.mol2"
    )

    lower = Decimal(env("MW_LOWER"))
    upper = mw + Decimal(env("MW_UPPER_MARGIN"))

    if upper <= lower:
        raise RuntimeError(f"Invalid MW limits: {system}")

    stats = {
        "System": system,
        "Reference_MW": str(mw),
        "MW_Lower": str(lower),
        "MW_Upper": str(upper),
        "Scaffolds": counts["scaffold"],
        "Linkers": counts["linker"],
        "Sidechains": counts["sidechain"],
        "Requested_Anchors": sum(counts.values()),
        **torsions,
    }

    output_names = [
        f"{system}_scaffold.mol2",
        f"{system}_linker.mol2",
        f"{system}_sidechain.mol2",
        f"{system}_focused_torsion.dat",
        f"{system}_combined_torsion.dat",
        "Reference_ranked.mol2",
    ]

    manifest = {
        "Statistics": stats,
        "Source_SHA256": source_hashes,
        "Output_SHA256": {
            name: sha256(directory / name)
            for name in output_names
        },
    }

    (directory / "preparation.json").write_text(
        json.dumps(manifest, indent=2) + "\n"
    )

    directory.rename(destination)

    print(
        f"PASS: {system} | MW={mw} | "
        f"limits={lower}-{upper} | "
        f"anchors={stats['Requested_Anchors']}",
        flush=True
    )

    return stats


def generate_inputs(system, files, stats):
    library = LIBRARY_ROOT / system

    growth = {
        **GROWTH,
        "dn_fraglib_scaffold_file":
            str(library / f"{system}_scaffold.mol2"),
        "dn_fraglib_linker_file":
            str(library / f"{system}_linker.mol2"),
        "dn_fraglib_sidechain_file":
            str(library / f"{system}_sidechain.mol2"),
        "dn_torenv_table":
            str(library / f"{system}_combined_torsion.dat"),
        "dn_unique_anchors":
            stats["Requested_Anchors"],
        "dn_max_grow_layers": env("N_LAYERS"),
        "dn_max_root_size": env("MAX_ROOT_SIZE"),
        "dn_max_layer_size": env("MAX_LAYER_SIZE"),
        "dn_mol_wt_cutoff_type": env("MW_CUTOFF_TYPE"),
        "dn_lower_constraint_mol_wt": stats["MW_Lower"],
        "dn_upper_constraint_mol_wt": stats["MW_Upper"],
        "dn_constraint_rot_bon": env("ROTATABLE_BONDS"),
        "dn_constraint_formal_charge": env("FORMAL_CHARGE"),
        "receptor_site_file": str(files["spheres"]),
        "simplex_random_seed": env("RANDOM_SEED"),
    }

    tasks = []
    generated = []

    for score in SCORES:
        for method in METHODS:
            inputs = INPUT_ROOT / system / score / method
            results = RESULT_ROOT / system / score / method

            results.mkdir(parents=True, exist_ok=True)

            prefix = (
                "DRef_ON" if method == "DRef" else "WRef_OFF"
            )

            dn = {
                **COMMON,
                **growth,
                **scoring(score, "Growth", files),
                "dn_use_dynamic_reference":
                    "yes" if method == "DRef" else "no",
                "dn_output_prefix": prefix,
            }

            if method == "DRef":
                dn["dynamic_reference_score_type"] = (
                    "VOS" if score == "VOL" else score
                )

            path = inputs / "dn_generic.in"
            write_input(path, dn)
            generated.append(path)

            for stage, rescore_function in (
                ("Similarity", score),
                ("Combined", score),
                ("Tanimoto", "TAN"),
            ):
                settings = {
                    **COMMON,
                    **RESCORE,
                    **scoring(
                        rescore_function,
                        stage,
                        files
                    ),
                    "ligand_atom_file":
                        str(results / "rescore_input.mol2"),
                    "ligand_outfile_prefix": "Rescored",
                }

                path = inputs / f"rescore_{stage.lower()}.in"

                write_input(path, settings)
                generated.append(path)

            tasks.append({
                "System": system,
                "Score": score,
                "Method": method,
                "Input_Directory": str(inputs),
                "Result_Directory": str(results),
            })

    return tasks, generated


def write_csv(path, records, delimiter=","):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(records[0]),
            delimiter=delimiter
        )

        writer.writeheader()
        writer.writerows(records)


def plot_molecular_weights(records, destination):
    records = sorted(
        records,
        key=lambda row: float(row["Reference_MW"])
    )

    names = [row["System"] for row in records]
    weights = [
        float(row["Reference_MW"])
        for row in records
    ]

    uppers = [
        float(row["MW_Upper"])
        for row in records
    ]

    fig, ax = plt.subplots(figsize=(13, 6))

    ax.bar(
        names,
        weights,
        color="#2563eb",
        label="Reference MW"
    )

    ax.scatter(
        names,
        uppers,
        color="#dc2626",
        label="Upper MW constraint",
        zorder=3
    )

    ax.axhline(
        float(env("MW_LOWER")),
        color="black",
        linestyle="--",
        label="Lower MW constraint"
    )

    ax.set_ylabel("Molecular weight (Da)")
    ax.set_xlabel("System")
    ax.tick_params(axis="x", rotation=60)
    ax.legend(frameon=False)
    fig.tight_layout()

    for extension in ("png", "pdf"):
        fig.savefig(
            destination / f"Reference_MW_By_System.{extension}",
            dpi=300
        )

    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 5))

    ax.hist(
        weights,
        bins=[200, 300, 400, 500, 600, 700, 800],
        color="#2563eb",
        edgecolor="white"
    )

    ax.set_xlabel("Reference molecular weight (Da)")
    ax.set_ylabel("Number of systems")
    fig.tight_layout()

    for extension in ("png", "pdf"):
        fig.savefig(
            destination / f"Reference_MW_Distribution.{extension}",
            dpi=300
        )

    plt.close(fig)


def main():
    requested = sys.argv[1:]

    if requested == ["all"] or not requested:
        selected = SYSTEMS
    else:
        selected = requested

    if not selected or len(set(selected)) != len(selected):
        raise RuntimeError("Invalid system selection.")

    if not set(selected) <= set(SYSTEMS):
        raise RuntimeError("Unknown system requested.")

    if selected == SYSTEMS:
        tag = "All_Systems"
        manifest_path = SCRIPT_ROOT / "tasks.tsv"
    else:
        tag = "Pilot_" + "_".join(selected)
        manifest_path = SCRIPT_ROOT / f"tasks.{tag}.tsv"

    destination = ANALYSIS_ROOT / "Preparation" / tag
    destination.mkdir(parents=True, exist_ok=True)

    for path in (
        DOCK_BIN,
        GENERIC_TORENV,
        *PARAM_FILES.values(),
    ):
        require(path)

    # Validate all selected systems before generating outputs.
    validated = {
        system: system_files(system)
        for system in selected
    }

    statistics = []
    tasks = []
    checksums = {
        DOCK_BIN,
        GENERIC_TORENV,
        ROOT / "000.configuration.sh",
        SCRIPT_ROOT / "prepare_systems.py",
        *PARAM_FILES.values(),
    }

    for system, files in validated.items():
        stats = prepare_system(system, files)
        statistics.append(stats)

        system_tasks, generated = generate_inputs(
            system, files, stats
        )

        tasks.extend(system_tasks)
        checksums.update(generated)

        checksums.update(
            path for key, path in files.items()
            if key != "grid_prefix"
        )

        prep = LIBRARY_ROOT / system

        saved = json.loads(
            (prep / "preparation.json").read_text()
        )

        checksums.add(prep / "preparation.json")

        checksums.update(
            prep / name
            for name in saved["Output_SHA256"]
        )

    expected = len(selected) * len(SCORES) * len(METHODS)

    if len(tasks) != expected:
        raise RuntimeError("Incorrect task manifest size.")

    write_csv(
        destination / "System_Parameters.csv",
        statistics
    )

    plot_molecular_weights(statistics, destination)

    write_csv(
        manifest_path,
        tasks,
        delimiter="\t"
    )

    checksum_file = destination / "input_checksums.sha256"

    checksum_file.write_text(
        "".join(
            f"{sha256(path)}  {path}\n"
            for path in sorted(checksums)
        )
    )

    print()
    print(f"Prepared systems: {len(selected)}")
    print(f"De novo calculations: {len(tasks)}")
    print(f"Rescoring calculations: {len(tasks) * 3}")
    print(f"Native DOCK inputs: {len(tasks) * 4}")
    print(f"Task manifest: {manifest_path}")
    print(f"Preparation analysis: {destination}")


if __name__ == "__main__":
    main()
