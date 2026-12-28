"""Adapted from I.O. Amanor's Mult-Grid-Generation-in-Dock6 workflow."""

import array
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import struct
import subprocess
import sys
import tempfile

env = os.environ.__getitem__

DEST = Path(env("MG_ROOT")).resolve()


def sha256(path):

    checksum = hashlib.sha256()

    with path.open("rb") as handle:

        for block in iter(
            lambda: handle.read(1024 * 1024), b""
        ):
            checksum.update(block)

    return checksum.hexdigest()


def atom_rows(path):

    lines = path.read_text().splitlines()

    if lines.count("@<TRIPOS>MOLECULE") != 1:
        raise ValueError(f"Expected one molecule: {path}")

    if "@<TRIPOS>SUBSTRUCTURE" not in lines:
        raise ValueError(f"Missing substructures: {path}")

    rows = []
    active = False

    for line in lines:

        if line.startswith("@<TRIPOS>"):

            active = line == "@<TRIPOS>ATOM"
            continue

        if active and line.strip():

            fields = line.split()

            if len(fields) < 9:
                raise ValueError(f"Incomplete atom: {path}: {line}")

            if not all(
                math.isfinite(float(fields[index]))
                for index in (2, 3, 4, 8)
            ):
                raise ValueError(f"Nonfinite receptor atom: {path}")

            rows.append(fields)

    # The native DOCK splitter uses sequential atom indices.
    if not rows or [int(a[0]) for a in rows] != list(
        range(1, len(rows) + 1)
    ):
        raise ValueError(
            f"Native splitter requires sequential atom IDs: {path}"
        )

    marker = lines.index("@<TRIPOS>MOLECULE")
    expected = int(lines[marker + 2].split()[0])

    if len(rows) != expected:
        raise ValueError(f"Incorrect atom count: {path}")

    return rows



def inputs():
    keys = (
        "RECEPTOR", "REFERENCE", "DOCK_BIN",
        "MG_BOX", "MG_GRID_BIN", "MG_NATIVE",
        "MG_MOL2", "MG_VDW_FILE", "VDW_FILE",
        "FLEX_FILE", "FLEX_DRIVE", "CHEM_FILE",
    )

    paths = {
        key: Path(env(key)).resolve()
        for key in keys
    }

    paths["WHOLE_BMP"] = Path(
        env("GRID_PREFIX") + ".bmp"
    ).resolve()

    for path in paths.values():
        if not path.is_file() or not path.stat().st_size:
            raise FileNotFoundError(path)

    for key in ("DOCK_BIN", "MG_GRID_BIN"):
        if not os.access(paths[key], os.X_OK):
            raise ValueError(f"Not executable: {paths[key]}")

    with paths["WHOLE_BMP"].open("rb") as handle:
        geometry = handle.read(32)

    size, spacing, ox, oy, oz, nx, ny, nz = struct.unpack(
        "=if3f3i", geometry
    )

    if (
        size != nx * ny * nz
        or min(nx, ny, nz) < 4
        or spacing <= 0
        or not all(
            math.isfinite(v)
            for v in (spacing, ox, oy, oz)
        )
    ):
        raise ValueError("Invalid whole-receptor grid geometry.")

    requested = env("MG_GRID_SPACING")

    if requested != "auto" and not math.isclose(
        float(requested), spacing, abs_tol=1e-6
    ):
        raise ValueError(
            "Multigrid spacing must match the whole-receptor grid."
        )

    residues = {}
    previous = 0

    for atom in atom_rows(paths["RECEPTOR"]):
        rid = int(atom[6])

        if rid <= 0 or rid < previous:
            raise ValueError(
                "Receptor residue IDs must be positive and monotonic."
            )

        residues.setdefault(rid, []).append(atom)
        previous = rid

    if any(
        len({a[7] for a in atoms}) != 1
        for atoms in residues.values()
    ):
        raise ValueError("Ambiguous receptor residue names.")

    count = int(env("MG_COMPONENT_COUNT"))

    if count < 2 or len(residues) < count:
        raise ValueError(
            f"Cannot construct {count} nonempty components."
        )

    weights = [
        float(env(f"MG_IMPORTANCE_{term}_WEIGHT"))
        for term in ("VDW", "ES", "HB")
    ]

    if not all(
        math.isfinite(w) and w >= 0 for w in weights
    ) or not any(weights):
        raise ValueError("Invalid residue importance weights.")

    settings = {
        "spacing": format(spacing, ".7g"),
        "attractive": int(env("ATT_EXP")),
        "repulsive": int(env("REP_EXP")),
        "dielectric_factor": env("DIEL"),
        "distance_dielectric": env("USE_DDD"),
        "rep_rad_scale": env("REP_RAD_SCALE"),
        "cutoff": env("MG_CUTOFF"),
        "bump_overlap": env("MG_BUMP_OVERLAP"),
        "component_count": count,
        "importance_weights": weights,
    }

    signature = {
        "inputs": {
            key: {
                "path": str(path),
                "sha256": sha256(path),
            }
            for key, path in paths.items()
        },
        "settings": settings,
        "scoring_params": {
            key: env(key)
            for key in ("COMMON_PARAMS", "RESCORE_PARAMS")
        },
        "generator_sha256": sha256(Path(__file__)),
    }

    return paths, geometry, settings, signature, residues


def component_groups(residues, selected, count):

    if (
        len(selected) != count - 1
        or selected != sorted(set(selected))
        or not set(selected) <= set(residues)
    ):
        raise ValueError("Invalid selected residue IDs.")

    selected_set = set(selected)

    remaining = [
        rid for rid in residues
        if rid not in selected_set
    ]

    if not remaining:
        raise ValueError("Empty remainder.")

    return [
        ([rid], f"resid_{rid:03d}")
        for rid in selected
    ] + [
        (remaining, "resid_remaining")
    ]


def select_residues(stage, paths, residues, settings):

    # I.O. Amanor: rank receptor residues using the native
    # Cartesian footprint of the fixed reference ligand.

    directory = stage / "selection"

    params = {}

    for key in ("COMMON_PARAMS", "RESCORE_PARAMS"):
        params.update(
            line.split(maxsplit=1)
            for line in env(key).splitlines()
            if line.strip()
        )

    for key in list(params):
        if key.startswith("descriptor_use_"):
            params[key] = "no"

    for key in (
        "grid_score", "multigrid_score", "hungarian",
        "pharmacophore_score", "volume_overlap",
        "tanimoto", "continuous_score",
    ):
        params["descriptor_use_" + key] = "no"

    params.update({
        "descriptor_score_primary": "yes",
        "descriptor_use_footprint_similarity": "yes",
        "descriptor_weight_fps_score": "1",

        "ligand_atom_file": str(paths["REFERENCE"]),
        "ligand_outfile_prefix": "Reference_Footprint",

        "vdw_defn_file": str(paths["VDW_FILE"]),
        "flex_defn_file": str(paths["FLEX_FILE"]),
        "flex_drive_file": str(paths["FLEX_DRIVE"]),

        "descriptor_fps_score_use_footprint_reference_mol2":
            "yes",

        "descriptor_fps_score_footprint_reference_mol2_filename":
            str(paths["REFERENCE"]),

        "descriptor_fps_score_foot_compare_type":
            "Euclidean",

        "descriptor_fps_score_normalize_foot":
            "no",

        "descriptor_fps_score_foot_comp_all_residue":
            "no",

        "descriptor_fps_score_choose_foot_range_type":
            "specify_range",

        "descriptor_fps_score_range":
            f"1-{len(residues)}",

        "descriptor_fps_score_use_remainder":
            "no",

        "descriptor_fps_score_receptor_filename":
            str(paths["RECEPTOR"]),

        "descriptor_fps_score_vdw_att_exp":
            str(settings["attractive"]),

        "descriptor_fps_score_vdw_rep_exp":
            str(settings["repulsive"]),

        "descriptor_fps_score_vdw_rep_rad_scale":
            settings["rep_rad_scale"],

        "descriptor_fps_score_use_distance_dependent_dielectric":
            settings["distance_dielectric"],

        "descriptor_fps_score_dielectric":
            settings["dielectric_factor"],

        "descriptor_fps_score_vdw_fp_scale": "1",
        "descriptor_fps_score_es_fp_scale": "1",
        "descriptor_fps_score_hb_fp_scale": "0",
    })

    (directory / "reference_footprint.in").write_text(
        "".join(
            f"{key:<65} {value}\n"
            for key, value in params.items()
        )
    )

    with (
        directory / "reference_footprint.stdout.log"
    ).open("w") as log:

        subprocess.run(
            [
                str(paths["DOCK_BIN"]),
                "-i", "reference_footprint.in",
                "-o", "reference_footprint.dockout",
            ],
            cwd=directory,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
        )

    ranked = directory / "Reference_Footprint_ranked.mol2"
    score_text = ranked.read_text()

    if score_text.count("@<TRIPOS>MOLECULE") != 1:
        raise ValueError(
            "Expected exactly one scored reference ligand."
        )

    dockout = (
        directory / "reference_footprint.dockout"
    ).read_text()

    if "Total elapsed time:" not in dockout:
        raise ValueError(
            "Native reference scoring did not complete."
        )

    # Native FPS reports sequential footprint positions.
    # Map these positions to the original MOL2 residue IDs.

    ids = list(residues)
    terms = ("vdw", "es", "hb")

    values = {
        term: {}
        for term in terms
    }

    term = None

    for line in score_text.splitlines():

        header = re.fullmatch(
            r"\s*#\s*footprint type:\s*(vdw|es|hb)\s*",
            line,
        )

        if header:
            term = header.group(1)
            continue

        row = re.fullmatch(
            r"\s*#\s*(\d+),([^,]+),([^,]+),([^,]+)\s*",
            line,
        )

        if not row or term is None:
            continue

        index = int(row.group(1))

        if (
            not 0 <= index < len(ids)
            or index in values[term]
        ):
            raise ValueError(
                f"Invalid or duplicate footprint row: {line}"
            )

        rid = ids[index]

        if row.group(2).strip() != residues[rid][0][7]:
            raise ValueError(
                f"Footprint residue mismatch: {line}, MOL2 ID {rid}"
            )

        ref, pose = map(float, row.groups()[2:])

        if not all(math.isfinite(v) for v in (ref, pose)):
            raise ValueError(f"Nonfinite footprint: {line}")

        if term != "hb" and not math.isclose(
            ref, pose,
            rel_tol=1e-5,
            abs_tol=1e-4,
        ):
            raise ValueError(
                f"Reference self-score mismatch: {line}"
            )

        values[term][index] = ref

    for term in terms:
        if set(values[term]) != set(range(len(ids))):
            raise ValueError(
                f"Incomplete native {term} footprint."
            )

    totals = [
        sum(abs(v) for v in values[term].values())
        for term in terms
    ]

    weights = settings["importance_weights"]

    if not any(
        total > 0 and weight > 0
        for total, weight in zip(totals, weights)
    ):
        raise ValueError(
            "No nonzero weighted reference interactions."
        )

    ranking = []

    for index, rid in enumerate(ids):

        raw = [
            values[term][index]
            for term in terms
        ]

        normalized = [
            abs(value) / total if total else 0.0
            for value, total in zip(raw, totals)
        ]

        importance = sum(
            weight * value
            for weight, value in zip(weights, normalized)
        )

        ranking.append(
            (importance, rid, raw, normalized)
        )

    ranking.sort(
        key=lambda row: (-row[0], row[1])
    )

    selected = sorted(
        row[1]
        for row in ranking[
            :settings["component_count"] - 1
        ]
    )

    with (
        directory / "residue_importance.tsv"
    ).open("w") as handle:

        writer = csv.writer(handle, delimiter="\t")

        writer.writerow([
            "rank",
            "mol2_residue_id",
            "residue_name",
            "vdw",
            "es",
            "hb",
            "normalized_vdw",
            "normalized_es",
            "normalized_hb",
            "importance",
            "individual_grid",
        ])

        for rank, (score, rid, raw, norm) in enumerate(
            ranking, 1
        ):
            writer.writerow([
                rank,
                rid,
                residues[rid][0][7],
                *raw,
                *norm,
                score,
                int(rid in selected),
            ])

    (directory / "selected_residue_ids.txt").write_text(
        "".join(f"{rid}\n" for rid in selected)
    )

    return selected


def validate_cached():

    _, _, settings, signature, residues = inputs()

    if not DEST.is_dir():
        raise FileNotFoundError(
            f"Run 001.generate_multigrids.sh first: {DEST}"
        )

    metadata = json.loads(
        (DEST / "manifest.json").read_text()
    )

    if metadata["signature"] != signature:
        raise ValueError(
            "Multigrid source or settings changed. "
            "Archive the old set first."
        )

    components = component_groups(
        residues,
        metadata["selected_residues"],
        settings["component_count"],
    )

    expected = [
        str(DEST / "grids" / prefix)
        for _, prefix in components
    ]

    if (
        DEST / "grid_prefixes.txt"
    ).read_text().splitlines() != expected:
        raise ValueError("Incorrect cached component order.")

    required = {
        f"grids/{prefix}{suffix}"
        for _, prefix in components
        for suffix in (".nrg", ".bmp")
    }

    if set(metadata["grids"]) != required:
        raise ValueError("Incomplete cached grid manifest.")

    for name in (
        "selection/selected_residue_ids.txt",
        "selection/residue_importance.tsv",
        "selection/grid_components.tsv",
    ):
        if name not in metadata["selection_files"]:
            raise ValueError(
                f"Missing selection provenance: {name}"
            )

    for name, digest in {
        **metadata["grids"],
        **metadata["selection_files"],
    }.items():

        if sha256(DEST / name) != digest:
            raise ValueError(
                f"Changed cache file: {name}"
            )

    print(f"Validated {len(expected)} multigrid components.")

    return [Path(p) for p in expected]


def validate_pair(prefix, geometry, settings):

    energy = prefix.with_suffix(".nrg")
    bump = prefix.with_suffix(".bmp")

    with energy.open("rb") as handle:

        size, model, att, rep = struct.unpack(
            "=4i", handle.read(16)
        )

        expected_size = struct.unpack(
            "=i", geometry[:4]
        )[0]

        if (
            size != expected_size
            or model != ord("a")
            or (att, rep) != (
                settings["attractive"],
                settings["repulsive"],
            )
            or energy.stat().st_size != 16 + 12 * size
        ):
            raise ValueError(f"Invalid energy grid: {energy}")

        # Validate energy arrays without loading all grids into memory.
        for block in iter(
            lambda: handle.read(4 * 262144), b""
        ):

            values = array.array("f")
            values.frombytes(block)

            if not all(math.isfinite(value) for value in values):
                raise ValueError(f"Nonfinite energies: {energy}")

    with bump.open("rb") as handle:

        if (
            handle.read(32) != geometry
            or bump.stat().st_size < 32 + size
        ):
            raise ValueError(f"Incompatible bump grid: {bump}")





def generate():

    if DEST.exists():

        validate_cached()
        return

    paths, geometry, settings, signature, residues = inputs()

    DEST.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    # Prepare in a temporary directory so incomplete calculations
    # cannot be mistaken for successfully generated grids.
    stage = Path(
        tempfile.mkdtemp(
            prefix=".multigrids-",
            dir=DEST.parent,
        )
    )

    for name in (
        "inputs",
        "software",
        "grids",
        "selection",
        "logs",
    ):
        (stage / name).mkdir()

    print(f'Generating {settings["component_count"]} grids in {stage}', flush=True)

    # Short relative filenames avoid legacy GRID filename limits.
    for key, name in (
        ("RECEPTOR", "receptor.mol2"),
        ("MG_BOX", "box.pdb"),
        ("MG_VDW_FILE", "vdw.defn"),
        ("CHEM_FILE", "chem.defn"),
    ):

        (stage / "inputs" / name).symlink_to(paths[key])

    shutil.copy2(
        paths["MG_MOL2"],
        stage / "software/mol2.py",
    )

    # Adapt a local copy of the native multigrid wrapper.
    # Do not modify the installed DOCK6 utilities.
    native = paths["MG_NATIVE"].read_text()

    pattern = r"(?m)^([ \t]*)gridpath[ \t]*=.*$"

    native, count = re.subn(
        pattern,
        lambda match: (
            match[1]
            + "gridpath = "
            + repr(
                shlex.quote(str(paths["MG_GRID_BIN"]))
            )
        ),
        native,
    )

    anchor = "from __future__ import print_function"

    if (
        count != 1
        or "os.system(" not in native
        or native.count(anchor) != 1
    ):
        raise ValueError(
            "Native multigrid utility changed; inspect it first."
        )

    # Checked commands stop on failed grid generation or renaming.
    native = native.replace(
        "os.system(",
        "checked_system(",
    )

    native = native.replace(
        anchor,
        anchor + """
import subprocess

def checked_system(command):
    print("Executing:", command, flush=True)
    subprocess.run(command, shell=True, check=True)
""",
        1,
    )

    wrapper = (
        stage / "software/multigrid_fp_gen_checked.py"
    )

    compile(native, str(wrapper), "exec")
    wrapper.write_text(native)

    grid = stage / "grids"

    (grid / "grid.in").write_text(
        f"""allow_non_integral_charges yes
compute_grids yes
grid_spacing {settings['spacing']}
output_molecule yes
contact_score no
chemical_score no
energy_score yes
energy_cutoff_distance {settings['cutoff']}
atom_model a
attractive_exponent {settings['attractive']}
repulsive_exponent {settings['repulsive']}
distance_dielectric {settings['distance_dielectric']}
dielectric_factor {settings['dielectric_factor']}
bump_filter yes
bump_overlap {settings['bump_overlap']}
receptor_file temp.mol2
box_file ../inputs/box.pdb
vdw_definition_file ../inputs/vdw.defn
chemical_definition_file ../inputs/chem.defn
score_grid_prefix temp.rec
receptor_out_file temp.rec.grid.mol2
"""
    )

    selected_ids = select_residues(
        stage, paths, residues, settings
    )

    components = component_groups(
        residues, selected_ids, settings["component_count"]
    )

    selected = [str(rid) for rid in selected_ids]

    print(
        f"Selected {len(selected_ids)} residues; "
        f"remainder: {len(components[-1][0])}",
        flush=True,
    )

    with (stage / "selection/grid_components.tsv").open("w") as f:
        writer = csv.writer(f, delimiter="\t")

        writer.writerow([
            "grid_index",
            "mol2_residue_id",
            "residue_name",
            "atom_count",
            "grid_prefix",
        ])

        for index, (group, prefix) in enumerate(components):
            for residue_id in group:
                writer.writerow([
                    index,
                    residue_id,
                    residues[residue_id][0][7],
                    len(residues[residue_id]),
                    prefix,
                ])

    # Execute the existing native DOCK multigrid generator.
    with (
        stage / "logs/grid_generation.log"
    ).open("w") as handle:

        subprocess.run(
            [
                sys.executable,
                "-u",
                str(wrapper),
                "../inputs/receptor.mol2",
                "resid",
                "grid.in",
                *selected,
            ],
            cwd=grid,
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=True,
        )

    hashes = {}

    # Verify source atoms, atomic charges, grid geometry and energy.
    for resid, prefix in components:

        actual = atom_rows(
            grid / f"{prefix}.mol2"
        )

        expected = [atom for residue_id in resid for atom in residues[residue_id]]

        if len(actual) != len(expected):
            raise ValueError(
                f"Incorrect component atom count: {prefix}"
            )

        for a, b in zip(actual, expected):

            if any(
                a[index] != b[index]
                for index in (1, 5, 7)
            ) or any(
                not math.isclose(
                    float(a[index]),
                    float(b[index]),
                    rel_tol=0,
                    abs_tol=5.1e-5,
                )
                for index in (2, 3, 4, 8)
            ):
                raise ValueError(
                    f"Component atom mismatch: {prefix}"
                )

        validate_pair(
            grid / prefix,
            geometry,
            settings,
        )

        for suffix in (".nrg", ".bmp"):

            name = f"grids/{prefix}{suffix}"
            hashes[name] = sha256(stage / name)

    # Ensure source files did not change during generation.
    if inputs()[3] != signature:
        raise ValueError(
            "Grid generation inputs changed during the calculation."
        )

    (stage / "grid_prefixes.txt").write_text(
        "".join(
            str(DEST / "grids" / prefix) + "\n"
            for _, prefix in components
        )
    )

    (stage / "manifest.json").write_text(
        json.dumps({
            "signature": signature,
            "grids": hashes,
        "selected_residues": selected_ids,
        "selection_files": {
            str(p.relative_to(stage)): sha256(p)
            for p in (stage / "selection").iterdir()
            if p.is_file()
        },
        }, indent=2) + "\n"
    )

    # Publish the complete cache only after successful validation.
    if DEST.exists():
        raise FileExistsError(DEST)

    stage.rename(DEST)

    print(
        f"Successfully generated {len(components)} "
        f"component grid pairs: {DEST}"
    )



if __name__ == "__main__":

    action = sys.argv[1:]

    if action == ["status"]:

        if not DEST.exists():
            print("Multigrids have not been generated.")
            sys.exit(1)

        validate_cached()

    elif action == ["prepare"]:

        _, _, settings, _, residues = inputs()

        count = settings["component_count"]

        print(f"Receptor residues: {len(residues)}")
        print(f"Individual residue grids: {count - 1}")
        print(
            f"Residues in remainder: "
            f"{len(residues) - count + 1}"
        )
        print(f"Total grid components: {count}")
        print(f"Grid settings: {settings}")

    elif action == ["generate"]:

        generate()

    else:

        raise SystemExit(
            "Usage: generate_multigrids.py prepare|status|generate"
        )
