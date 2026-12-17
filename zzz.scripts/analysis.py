#!/usr/bin/env python3

import os
import csv
import math
import re
import hashlib
from pathlib import Path

import numpy as np
from scipy.stats import gaussian_kde

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
RESULT_ROOT = ROOT / "zzz.results"
ANALYSIS_ROOT = ROOT / "zzz.analysis"

PERCENTAGES = [
    float(x)
    for x in os.environ["TOP_PERCENTAGES"].split()
]

N_TOP = int(os.environ["N_TOP"])

METHODS = ("DRef", "WRef")
COLORS = {"DRef": "#2563eb", "WRef": "#dc2626"}

PREFIXES = {
    "DRef": "DRef_ON",
    "WRef": "WRef_OFF",
}

META_PATTERN = re.compile(
    r"^\s*#{3,}\s*([A-Za-z_][A-Za-z0-9_]*)\s*:\s*(\S+)"
)

if not PERCENTAGES or any(
    not 0 < p <= 100 for p in PERCENTAGES
):
    raise ValueError("Percentages must be in (0, 100].")

if N_TOP < 1:
    raise ValueError("N_TOP must be positive.")

def sha256(path):
    digest = hashlib.sha256()

    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(block)

    return digest.hexdigest()

def read_mol2(path, score):
    records = []
    meta = {}
    expect_name = False
    similarity_key = None

    with path.open() as fh:
        for line in fh:

            match = META_PATTERN.match(line)

            if match:
                meta[match.group(1)] = match.group(2)

            if line.strip() == "@<TRIPOS>MOLECULE":
                expect_name = True
                continue

            if not expect_name:
                continue

            expect_name = False

            # I.O. Amanor: use the native unweighted
            # Tanimoto coefficient from the MOL2 header.
            similarity_key = "Tanimoto_Score"

            required = ["Descriptor_Score", similarity_key]

            missing = [key for key in required if key not in meta]

            if missing:
                raise ValueError(
                    f"{path}: molecule {len(records)+1}: "
                    f"missing {missing}"
                )

            descriptor = float(meta["Descriptor_Score"])
            similarity = float(meta[similarity_key])

            grid = None

            expected = -similarity

            values = [descriptor, similarity]

            if grid is not None:
                values.append(grid)

            if not all(math.isfinite(v) for v in values):
                raise ValueError(f"{path}: nonfinite score")

            if not math.isclose(
                descriptor,
                expected,
                rel_tol=0,
                abs_tol=0.05
            ):
                raise ValueError(
                    f"{path}: inconsistent Descriptor Score "
                    f"for molecule {len(records)+1}"
                )

            records.append({
                "Index": len(records) + 1,
                "Name": line.strip(),
                "Descriptor_Score": descriptor,
                "Grid_Score": grid,
                "Similarity_Score": similarity,
            })

            meta = {}

    if not records:
        raise ValueError(f"No molecules parsed: {path}")

    return sorted(
        records,
        key=lambda r: (r["Descriptor_Score"], r["Index"])
    )

def scores(records):
    return np.array(
        [r["Similarity_Score"] for r in records],
        dtype=float
    )

def write_records(path, datasets):
    fields = [
        "Method",
        "Rank",
        "Index",
        "Name",
        "Descriptor_Score",
        "Grid_Score",
        "Similarity_Score",
    ]

    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()

        for method in METHODS:
            for rank, record in enumerate(datasets[method], 1):
                writer.writerow({
                    "Method": method,
                    "Rank": rank,
                    **record,
                })

def summarize(method, subset, records, total):
    arr = scores(records)

    return {
        "Method": method,
        "Subset": subset,
        "Total_Molecules": total,
        "Selected_Molecules": len(arr),
        "Mean": np.mean(arr),
        "Median": np.median(arr),
        "SD": np.std(arr, ddof=1) if len(arr) > 1 else 0.0,
        "Min": np.min(arr),
        "Q1": np.percentile(arr, 25),
        "Q3": np.percentile(arr, 75),
        "Max": np.max(arr),
    }

def draw_kde(ax, selected, score, title):

    pooled = np.concatenate([
        scores(selected[m]) for m in METHODS
    ])

    span = max(np.ptp(pooled), 1e-3)
    padding = max(0.20 * span, 1e-3)

    x = np.linspace(
        pooled.min() - padding,
        pooled.max() + padding,
        600
    )

    for method in METHODS:

        arr = scores(selected[method])
        color = COLORS[method]
        label = f"{method} (n={len(arr)})"

        if len(arr) < 2 or np.ptp(arr) < 1e-12:

            ax.axvline(
                arr[0],
                color=color,
                linewidth=1.8,
                linestyle="--",
                label=label + " [KDE unavailable]"
            )

            continue

        kde = gaussian_kde(arr, bw_method="scott")
        density = kde(x)

        ax.plot(
            x,
            density,
            color=color,
            linewidth=2,
            label=label
        )

        ax.fill_between(
            x,
            density,
            color=color,
            alpha=0.16
        )
        ax.axvline(
            np.median(arr), color=color,
            linestyle="--", linewidth=1.3,
            alpha=0.85
        )

    ax.set_title(title)
    ax.set_xlabel("Full-reference Tanimoto Similarity")
    ax.set_ylabel("Density")
    ax.set_ylim(bottom=0)
    ax.legend(fontsize=8, frameon=False)

def save_figure(fig, path):
    fig.tight_layout()
    fig.savefig(path.with_suffix(".png"), dpi=300)
    fig.savefig(path.with_suffix(".pdf"))
    plt.close(fig)

def analyze(score):

    output = ANALYSIS_ROOT / score / "Similarity"
    data_dir = output / "data"
    fig_dir = output / "figures"
    stat_dir = output / "statistics"

    for directory in (data_dir, fig_dir, stat_dir):
        directory.mkdir(parents=True, exist_ok=True)

    datasets = {}
    checksums = []

    for method in METHODS:

        results = RESULT_ROOT / score / method

        if not (results / ".rescore.done").is_file():
            raise RuntimeError(
                f"Rescoring not complete: {score}/{method}"
            )

        path = results / (
            f"Rescored_{PREFIXES[method]}_ranked.mol2"
        )

        datasets[method] = read_mol2(path, score)

        checksums.append(
            f"{sha256(path)}  {path.relative_to(ROOT)}"
        )

        print(
            f"{score}/{method}: "
            f"{len(datasets[method])} molecules"
        )

    write_records(
        data_dir / "All_Rescored_Molecules.csv",
        datasets
    )

    summary = []

    ncols = 2
    nrows = math.ceil(len(PERCENTAGES) / ncols)

    panel, axes = plt.subplots(
        nrows,
        ncols,
        figsize=(11, 3.6 * nrows),
        squeeze=False
    )

    for i, percentage in enumerate(PERCENTAGES):

        selected = {}

        for method in METHODS:
            total = len(datasets[method])

            n = max(
                1,
                math.ceil(total * percentage / 100)
            )

            selected[method] = datasets[method][:n]

            summary.append(
                summarize(
                    method,
                    f"Top_{percentage:g}_Percent",
                    selected[method],
                    total
                )
            )

        # I.O. Amanor: percentages refer to each method's
        # entire generated population, not molecule counts.
        print(
            f"Top {percentage:g}%: "
            f"DRef={len(selected['DRef'])}, "
            f"WRef={len(selected['WRef'])}"
        )

        tag = f"Top_{percentage:g}_Percent"

        write_records(
            data_dir / f"{tag}.csv",
            selected
        )

        fig, ax = plt.subplots(figsize=(7, 5))

        draw_kde(
            ax,
            selected,
            score,
            f"{score}: Top {percentage:g}% of each population"
        )

        save_figure(
            fig,
            fig_dir / f"{score}_KDE_{tag}"
        )

        draw_kde(
            axes.flat[i],
            selected,
            score,
            f"Top {percentage:g}% of each population"
        )

    for ax in axes.flat[len(PERCENTAGES):]:
        ax.set_visible(False)

    panel.suptitle(
        f"2GQG: {score} DRef vs WRef",
        fontsize=15
    )

    save_figure(
        panel,
        fig_dir / f"{score}_KDE_All_Percentages"
    )

    # Equal-count comparison following the original FMS analysis.
    n_equal = min(
        N_TOP,
        *(len(datasets[m]) for m in METHODS)
    )

    selected = {
        m: datasets[m][:n_equal]
        for m in METHODS
    }

    write_records(
        data_dir / f"Top_{n_equal}_Molecules.csv",
        selected
    )

    fig, ax = plt.subplots(figsize=(7.2, 5.2))

    arrays = [scores(selected[m]) for m in METHODS]

    ax.boxplot(
        arrays,
        tick_labels=list(METHODS),
        showmeans=True,
        widths=0.45
    )

    for i, (method, arr) in enumerate(
        zip(METHODS, arrays), 1
    ):
        offsets = np.array([
            ((j % 9) - 4) * 0.022
            for j in range(len(arr))
        ])

        ax.scatter(
            i + offsets,
            arr,
            color=COLORS[method],
            s=15,
            alpha=0.65,
            zorder=3
        )

        summary.append(
            summarize(
                method,
                f"Top_{n_equal}_Molecules",
                selected[method],
                len(datasets[method])
            )
        )

    ax.set_ylabel("Full-reference Tanimoto Similarity")
    ax.set_title(
        f"Top {n_equal} molecules per method (equal count)"
    )

    ax.grid(axis="y", alpha=0.25)

    save_figure(
        fig,
        fig_dir / f"{score}_Top_{n_equal}_Boxplot"
    )

    with (stat_dir / "Summary_Statistics.csv").open(
        "w", newline=""
    ) as fh:

        writer = csv.DictWriter(
            fh,
            fieldnames=list(summary[0])
        )

        writer.writeheader()
        writer.writerows(summary)

    (output / "rescored_checksums.sha256").write_text(
        "\n".join(checksums) + "\n"
    )

    print(f"Analysis completed: {output}")

if __name__ == "__main__":
    # I.O. Amanor: analyze each TAN weight independently.
    for score in ("TAN_m50", "TAN_m100"):
        analyze(score)
