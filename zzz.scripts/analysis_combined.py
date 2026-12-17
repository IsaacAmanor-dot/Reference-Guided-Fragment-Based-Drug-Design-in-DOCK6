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

PREFIXES = {
    "DRef": "DRef_ON",
    "WRef": "WRef_OFF",
}

COLORS = {
    "DRef": "#2563eb",
    "WRef": "#dc2626",
}

META_PATTERN = re.compile(
    r"^\s*#{3,}\s*([A-Za-z_][A-Za-z0-9_]*)\s*:\s*(\S+)"
)

if not PERCENTAGES or any(
    not 0 < p <= 100 for p in PERCENTAGES
):
    raise ValueError("Invalid percentage thresholds")

if N_TOP < 1:
    raise ValueError("N_TOP must be positive")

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

    for line in path.open():

        match = META_PATTERN.match(line)

        if match:
            meta[match.group(1)] = match.group(2)

        if line.strip() == "@<TRIPOS>MOLECULE":
            expect_name = True
            continue

        if not expect_name:
            continue

        expect_name = False

        # I.O. Amanor: retain the native TAN similarity.
        similarity_key = "Tanimoto_Score"

        required = [
            "Descriptor_Score",
            "Grid_Score",
            similarity_key,
        ]

        if any(key not in meta for key in required):
            raise ValueError(
                f"{path}: missing scores for molecule "
                f"{len(records) + 1}; fields={sorted(meta)}"
            )

        descriptor = float(meta["Descriptor_Score"])
        grid = float(meta["Grid_Score"])
        similarity = float(meta[similarity_key])

        if not all(
            math.isfinite(x)
            for x in (descriptor, grid, similarity)
        ):
            raise ValueError(f"Nonfinite score: {path}")

        if not math.isclose(
            descriptor,
            grid - similarity,
            abs_tol=0.05,
            rel_tol=0
        ):
            raise ValueError(
                f"{path}: Descriptor Score != Grid - {score} "
                f"for molecule {len(records) + 1}"
            )

        records.append({
            "Index": len(records) + 1,
            "Name": line.strip(),
            "Descriptor_Score": descriptor,
            "Grid_Score": grid,
            f"{score}_Score": similarity,
        })

        meta = {}

    if not records:
        raise ValueError(f"No molecules found: {path}")

    return sorted(
        records,
        key=lambda r: (r["Descriptor_Score"], r["Index"])
    )

def values(records, metric):

    return np.array(
        [record[metric] for record in records],
        dtype=float
    )

def write_records(path, datasets, score):

    fields = [
        "Method",
        "Rank",
        "Index",
        "Name",
        "Descriptor_Score",
        "Grid_Score",
        f"{score}_Score",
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

def draw_kde(ax, selected, metric, title):

    pooled = np.concatenate([
        values(selected[m], metric)
        for m in METHODS
    ])

    span = max(np.ptp(pooled), 1e-3)
    padding = max(0.2 * span, 1e-3)

    x = np.linspace(
        pooled.min() - padding,
        pooled.max() + padding,
        600
    )

    for method in METHODS:

        arr = values(selected[method], metric)
        color = COLORS[method]
        label = f"{method} (n={len(arr)})"

        if len(arr) < 2 or np.ptp(arr) < 1e-12:

            ax.axvline(
                arr[0],
                color=color,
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
    ax.set_xlabel(
        "Full-reference Tanimoto Similarity"
        if metric in ("TAN_m50_Score", "TAN_m100_Score")
        else metric.replace("_", " ")
    )
    ax.set_ylabel("Density")
    ax.set_ylim(bottom=0)
    ax.legend(fontsize=8, frameon=False)

def save_figure(fig, path):

    fig.tight_layout()

    fig.savefig(path.with_suffix(".png"), dpi=300)
    fig.savefig(path.with_suffix(".pdf"))

    plt.close(fig)

def summarize(records, metric, method, subset, total):

    arr = values(records, metric)

    return {
        "Method": method,
        "Subset": subset,
        "Metric": metric,
        "Total_Molecules": total,
        "Selected_Molecules": len(arr),
        "Mean": np.mean(arr),
        "Median": np.median(arr),
        "SD": np.std(arr, ddof=1) if len(arr) > 1 else 0,
        "Min": np.min(arr),
        "Q1": np.percentile(arr, 25),
        "Q3": np.percentile(arr, 75),
        "Max": np.max(arr),
    }

def subset_label(tag):
    # I.O. Amanor: distinguish percentages from
    # independent equal-count molecule comparisons.
    if tag.startswith("Top_") and tag.endswith("_Percent"):
        percentage = tag[len("Top_"):-len("_Percent")]
        return f"Top {percentage}% of each population"

    if tag.startswith("Top_") and tag.endswith("_Molecules"):
        count = tag[len("Top_"):-len("_Molecules")]
        return f"Top {count} molecules (equal count)"

    return tag.replace("_", " ")


def analyze(score):

    output = ANALYSIS_ROOT / score / "Combined"

    data_dir = output / "data"
    fig_dir = output / "figures"
    stat_dir = output / "statistics"

    metrics = (
        "Grid_Score",
        "Descriptor_Score",
        f"{score}_Score",
    )

    for directory in (data_dir, fig_dir, stat_dir):
        directory.mkdir(parents=True, exist_ok=True)

    for metric in metrics:
        (fig_dir / metric).mkdir(exist_ok=True)

    datasets = {}
    checksums = []

    for method in METHODS:

        results = RESULT_ROOT / score / method

        if not (results / ".rescore_combined.done").is_file():
            raise RuntimeError(
                f"Combined rescoring incomplete: {score}/{method}"
            )

        path = results / (
            f"Rescored_Combined_{PREFIXES[method]}_ranked.mol2"
        )

        datasets[method] = read_mol2(path, score)

        checksums.append(
            f"{sha256(path)}  {path.relative_to(ROOT)}"
        )

        print(
            f"{score}/{method}: "
            f"{len(datasets[method])} combined rescored molecules"
        )

    write_records(
        data_dir / "All_Rescored_Molecules.csv",
        datasets,
        score
    )

    subsets = {}
    summary = []

    for percentage in PERCENTAGES:

        tag = f"Top_{percentage:g}_Percent"

        selected = {
            method: datasets[method][:
                max(
                    1,
                    math.ceil(
                        len(datasets[method]) * percentage / 100
                    )
                )
            ]
            for method in METHODS
        }

        subsets[tag] = selected

        print(
            f"Top {percentage:g}%: "
            f"DRef={len(selected['DRef'])}, "
            f"WRef={len(selected['WRef'])}"
        )

        write_records(
            data_dir / f"{tag}.csv",
            selected,
            score
        )

    n_equal = min(
        N_TOP,
        *(len(datasets[m]) for m in METHODS)
    )

    tag = f"Top_{n_equal}_Molecules"

    subsets[tag] = {
        method: datasets[method][:n_equal]
        for method in METHODS
    }

    write_records(
        data_dir / f"{tag}.csv",
        subsets[tag],
        score
    )

    for tag, selected in subsets.items():

        fig, axes = plt.subplots(
            1, 3, figsize=(16, 4.8)
        )

        for i, metric in enumerate(metrics):

            for method in METHODS:

                summary.append(
                    summarize(
                        selected[method],
                        metric,
                        method,
                        tag,
                        len(datasets[method])
                    )
                )

            single, ax = plt.subplots(figsize=(7, 5))

            draw_kde(
                ax,
                selected,
                metric,
                f"{score}: {subset_label(tag)}"
            )

            save_figure(
                single,
                fig_dir / metric / f"KDE_{tag}"
            )

            draw_kde(
                axes[i],
                selected,
                metric,
                metric.replace("_", " ")
            )

        fig.suptitle(
            f"2GQG {score}: {subset_label(tag)} "
            "(ranked by Descriptor Score)"
        )

        save_figure(
            fig,
            fig_dir / f"Combined_KDE_{tag}"
        )

    # All percentage distributions for each score.
    ncols = 2
    nrows = math.ceil(len(PERCENTAGES) / ncols)

    for metric in metrics:

        fig, axes = plt.subplots(
            nrows,
            ncols,
            figsize=(11, 3.6 * nrows),
            squeeze=False
        )

        for i, percentage in enumerate(PERCENTAGES):

            tag = f"Top_{percentage:g}_Percent"

            draw_kde(
                axes.flat[i],
                subsets[tag],
                metric,
                f"Top {percentage:g}%"
            )

        for ax in axes.flat[len(PERCENTAGES):]:
            ax.set_visible(False)

        fig.suptitle(
            f"2GQG {score}: {metric.replace('_', ' ')}"
        )

        save_figure(
            fig,
            fig_dir / metric / "KDE_All_Percentages"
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

    print(f"Combined analysis completed: {output}")

if __name__ == "__main__":

    # I.O. Amanor: analyze each TAN weight independently.
    for score in ("TAN_m50", "TAN_m100"):
        analyze(score)
