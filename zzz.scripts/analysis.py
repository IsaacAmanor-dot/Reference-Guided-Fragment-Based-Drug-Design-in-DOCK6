import os
import csv
import math
import re
from pathlib import Path

import numpy as np
from scipy.stats import gaussian_kde

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(os.environ["RESULT_ROOT"])
OUT = Path(os.environ["ANALYSIS_ROOT"])

SCORES = (
    Path(os.environ["SCRIPT_ROOT"]) / "cases.txt"
).read_text().split()

METHODS = ("DRef", "WRef")

COLORS = {
    "DRef": "#2563eb",
    "WRef": "#dc2626",
}

PERCENTAGES = [
    float(x)
    for x in os.environ["TOP_PERCENTAGES"].split()
]

TOP_N = int(os.environ["TOP_N"])

KEYS = {
    "HMS": "Hungarian_Matching_Similarity_Score",
    "FMS": "Pharmacophore_Score",
    "TAN": "Tanimoto_Score",
    "VOS": "Property_Volume_Score",
}

PATTERN = re.compile(
    r"^\s*#{3,}\s*([^\s:]+)\s*:\s*(\S+)"
)

def higher_is_better(score):

    return (
        score in ("TAN", "VOS")
        or (
            score.startswith("FPS")
            and os.environ["FPS_COMPARE"] == "Pearson"
        )
    )


def read_scores(path, score, stage):

    records = []
    metadata = {}
    expect_name = False

    sign = -1 if higher_is_better(score) else 1

    with path.open() as handle:

        for line in handle:

            match = PATTERN.match(line)

            if match:
                metadata[match[1]] = match[2]

            if line.strip() == "@<TRIPOS>MOLECULE":
                expect_name = True
                continue

            if not expect_name:
                continue

            expect_name = False

            def value(key):
                return float(metadata[key])

            if score == "FPS_Cartesian":

                similarity = (
                    value("desc_FPS_vdw_fps")
                    + value("desc_FPS_es_fps")
                )

                energy = (
                    value("Continuous_Score")
                    if stage == "Combined" else 0
                )

            elif score == "FPS_Multigrid":

                similarity = value("desc_MGS_vdw+es_fps")

                energy = (
                    float(os.environ["ENERGY_VDW"])
                    * value("desc_MGS_vdw_energy")
                    +
                    float(os.environ["ENERGY_ES"])
                    * value("desc_MGS_es_energy")
                    if stage == "Combined" else 0
                )

            else:

                similarity = value(KEYS[score])

                energy = (
                    value("Grid_Score")
                    if stage == "Combined" else 0
                )

            descriptor = value("Descriptor_Score")

            if score == "FPS_Multigrid":

                expected = energy + sign * similarity

            elif score == "FPS_Cartesian":

                expected = (
                    float(os.environ["RESCORE_GRID_WEIGHT"]) * energy
                    + sign * similarity
                )

            else:

                expected = (
                    float(os.environ["RESCORE_GRID_WEIGHT"]) * energy
                    +
                    float(os.environ[f"RESCORE_{score}_WEIGHT"])
                    * similarity
                )

            if not all(map(
                math.isfinite,
                (similarity, energy, descriptor)
            )):
                raise ValueError(f"Nonfinite score: {path}")

            if not math.isclose(
                descriptor,
                expected,
                rel_tol=0,
                abs_tol=0.08,
            ):
                raise ValueError(
                    f"Score identity failed: {path}, "
                    f"record {len(records) + 1}: "
                    f"{descriptor} != {expected}"
                )

            records.append({
                "Original_Index": len(records) + 1,
                "Molecule": line.strip(),
                "Similarity": similarity,
                "Energy": energy,
                "Descriptor": descriptor,
            })

            metadata = {}

    if stage == "Similarity":
        rank_key = lambda mol: sign * mol["Similarity"]
    else:
        rank_key = lambda mol: mol["Descriptor"]

    return sorted(records, key=rank_key)


def draw_kde(ax, selected, metric, xlabel, totals):

    for method in METHODS:

        values = np.array([
            mol[metric]
            for mol in selected[method]
        ])

        label = (
            f"{method} "
            f"(n={len(values)}/{totals[method]})"
        )

        if len(values) == 0:

            ax.plot([], [], color=COLORS[method], label=label)
            continue

        if len(values) < 2 or np.ptp(values) < 1e-12:

            ax.axvline(
                values[0],
                color=COLORS[method],
                label=label + "; no KDE",
            )

            continue

        kde = gaussian_kde(values)

        bandwidth = float(
            np.sqrt(kde.covariance[0, 0])
        )

        x = np.linspace(
            values.min() - 3 * bandwidth,
            values.max() + 3 * bandwidth,
            500,
        )

        y = kde(x)

        ax.plot(
            x, y,
            color=COLORS[method],
            linewidth=2.3,
            label=label,
        )

        ax.fill_between(
            x, y,
            color=COLORS[method],
            alpha=0.12,
        )

        ax.axvline(
            np.median(values),
            color=COLORS[method],
            linestyle="--",
            linewidth=1.1,
        )

    ax.set_xlabel(xlabel)
    ax.set_ylabel("Density")
    ax.legend(frameon=False)
    ax.grid(alpha=0.18)


def write_csv(path, records, fields):

    with path.open("w", newline="") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
        )

        writer.writeheader()
        writer.writerows(records)


summary = []

for score in SCORES:

    for stage in ("Similarity", "Combined"):

        records = {}

        for method in METHODS:

            directory = ROOT / method / score / "Rescore" / stage

            if not (directory / ".done").exists():
                raise SystemExit(
                    f"Rescoring incomplete: {directory}"
                )

            records[method] = (
                []
                if (directory / ".empty").exists()
                else read_scores(
                    directory / "Rescored_ranked.mol2",
                    score,
                    stage,
                )
            )

        destination = OUT / score / stage
        destination.mkdir(parents=True, exist_ok=True)

        totals = {
            method: len(records[method])
            for method in METHODS
        }

        metrics = (
            ["Similarity"]
            if stage == "Similarity"
            else ["Similarity", "Energy", "Descriptor"]
        )

        labels = {
            "Similarity": (
                f"{score} Score "
                + (
                    "(higher is better)"
                    if higher_is_better(score)
                    else "(lower is better)"
                )
            ),
            "Energy": "Receptor Interaction Energy",
            "Descriptor": "Descriptor Score (lower is better)",
        }

        selections = [
            (
                f"Top_{TOP_N}_Molecules",
                {
                    method: min(TOP_N, totals[method])
                    for method in METHODS
                },
            )
        ]

        selections.extend([
            (
                f"Top_{percentage:g}_Percent",
                {
                    method: math.ceil(
                        percentage * totals[method] / 100
                    )
                    for method in METHODS
                },
            )
            for percentage in PERCENTAGES
        ])

        for name, counts in selections:

            selected = {
                method: records[method][:counts[method]]
                for method in METHODS
            }

            fig, axes = plt.subplots(
                1,
                len(metrics),
                figsize=(6 * len(metrics), 5),
                squeeze=False,
            )

            for ax, metric in zip(axes[0], metrics):

                draw_kde(
                    ax,
                    selected,
                    metric,
                    labels[metric],
                    totals,
                )

                for method in METHODS:

                    values = np.array([
                        mol[metric]
                        for mol in selected[method]
                    ])

                    summary.append({
                        "Score": score,
                        "Stage": stage,
                        "Selection": name,
                        "Method": method,
                        "Metric": metric,
                        "Total": totals[method],
                        "Count": len(values),
                        "Mean": values.mean() if len(values) else "",
                        "Median": np.median(values) if len(values) else "",
                        "Std": values.std(ddof=1) if len(values) > 1 else "",
                        "Min": values.min() if len(values) else "",
                        "Max": values.max() if len(values) else "",
                    })

            fig.suptitle(name.replace("_", " "))
            fig.tight_layout()

            for extension in ("png", "pdf"):

                fig.savefig(
                    destination / f"{name}.{extension}",
                    dpi=300,
                )

            plt.close(fig)

        csv_records = [
            {
                "Method": method,
                "Rank": rank,
                **mol,
            }
            for method in METHODS
            for rank, mol in enumerate(records[method], 1)
        ]

        write_csv(
            destination / "All_Molecules.csv",
            csv_records,
            [
                "Method", "Rank", "Original_Index",
                "Molecule", "Similarity", "Energy", "Descriptor",
            ],
        )

        print(
            f"{score}/{stage}: "
            f"DRef={totals['DRef']}, "
            f"WRef={totals['WRef']}"
        )

(OUT / "Summary").mkdir(exist_ok=True)

write_csv(
    OUT / "Summary" / "statistics.csv",
    summary,
    [
        "Score", "Stage", "Selection", "Method",
        "Metric", "Total", "Count", "Mean", "Median",
        "Std", "Min", "Max",
    ],
)

print(f"\nAnalysis completed: {OUT}")
