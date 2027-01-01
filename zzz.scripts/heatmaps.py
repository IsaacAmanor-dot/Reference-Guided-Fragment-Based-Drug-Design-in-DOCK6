#!/usr/bin/env python3

import os

from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from matplotlib.colors import (
    ListedColormap,
    BoundaryNorm,
    Normalize,
)

from matplotlib.patches import Patch


OUT = Path(os.environ["ANALYSIS_ROOT"])
RESULT = Path(os.environ["RESULT_ROOT"])

SYSTEMS = os.environ["SYSTEMS"].split()
SCORES = os.environ["SCORES"].split()

METHODS = ("DRef", "WRef")


# Recovery thresholds ordered from poor to excellent.
CUTS = {
    "Tanimoto": (0.70, 0.80, 0.90, 1.00),
    "HMS": (-2.0, -3.0, -4.0, -4.5),
    "VOL": (0.60, 0.70, 0.80, 0.90),
}

SWEEPS = {
    "Tanimoto": (0.70, 0.80, 0.90, 0.95, 1.00),
    "HMS": (-2.0, -3.0, -4.0, -4.5),
    "VOL": (0.60, 0.70, 0.80, 0.90, 0.95),
}

PRIMARY = {
    "Tanimoto": 0.90,
    "HMS": -4.0,
    "VOL": 0.80,
}

CLASSES = [
    "Sampling failure",
    "Poor recovery",
    "Partial recovery",
    "Near-success",
    "Successful build",
    "Excellent recovery",
]

COLORS = [
    "#bdbdbd",
    "#d73027",
    "#fdae61",
    "#91bfdb",
    "#91cf60",
    "#1a9850",
]

RANGES = {
    "Tanimoto": [
        "No completed molecules",
        "< 0.70",
        "0.70 – < 0.80",
        "0.80 – < 0.90",
        "0.90 – < 1.00",
        "1.00",
    ],
    "HMS": [
        "No completed molecules",
        "> -2.0",
        "-3.0 < HMS ≤ -2.0",
        "-4.0 < HMS ≤ -3.0",
        "-4.5 < HMS ≤ -4.0",
        "HMS ≤ -4.5",
    ],
    "VOL": [
        "No completed molecules",
        "< 0.60",
        "0.60 – < 0.70",
        "0.70 – < 0.80",
        "0.80 – < 0.90",
        "≥ 0.90",
    ],
}


def hit(values, metric, threshold):

    if metric == "HMS":

        return values <= threshold

    return values >= threshold


def category(value, metric, n):

    if n == 0:

        return 0

    return 1 + sum(
        bool(hit(value, metric, cutoff))
        for cutoff in CUTS[metric]
    )


def class_name(value, metric, n):

    index = category(value, metric, n)

    if metric == "Tanimoto" and index == 5:

        return "Fingerprint identity"

    return CLASSES[index]


# Read the complete validated molecular populations.
def scores_for(system, score):

    path = (
        OUT / "Individual" / system / score
        / "All_Molecules.csv"
    )

    if not path.is_file():

        raise RuntimeError(
            f"Missing {path}; "
            "run bash 004.analysis.sh all first."
        )

    data = pd.read_csv(path)

    required = {
        "System",
        "Score",
        "Method",
        "Molecule_ID",
        "Similarity",
        "Tanimoto",
    }

    if not required <= set(data.columns):

        raise RuntimeError(
            f"Missing columns: {path}"
        )

    if len(data) and (
        not (data.System == system).all()
        or not (data.Score == score).all()
        or not data.Method.isin(METHODS).all()
    ):

        raise RuntimeError(
            f"Unexpected system, score or method: {path}"
        )

    groups = {}

    for method in METHODS:

        case = RESULT / system / score / method

        for marker in (
            ".denovo.done",
            ".rescore.done",
            ".denovo.count",
        ):

            if not (case / marker).is_file():

                raise RuntimeError(
                    f"Not a completed case: {case}/{marker}"
                )

        n = int(
            (case / ".denovo.count").read_text().strip()
        )

        d = data[data.Method == method].copy()

        expected = {
            f"M{i:09d}"
            for i in range(1, n + 1)
        }

        if (
            n < 0
            or len(d) != n
            or set(d.Molecule_ID) != expected
        ):

            raise RuntimeError(
                f"Count or molecule-ID mismatch: {case}"
            )

        for column in (
            "Similarity",
            "Tanimoto",
        ):

            d[column] = pd.to_numeric(
                d[column],
                errors="raise",
            )

        if not np.isfinite(
            d[["Similarity", "Tanimoto"]].to_numpy()
        ).all():

            raise RuntimeError(
                f"Nonfinite score: {case}"
            )

        bounded = ["Tanimoto"]

        if score == "VOL":

            bounded.append("Similarity")

        for column in bounded:

            if (
                (d[column] < -1e-6)
                | (d[column] > 1.000001)
            ).any():

                raise RuntimeError(
                    f"Invalid bounded score: {case}/{column}"
                )

        groups[method] = d

    return groups


def matrix(table, field):

    return table.pivot(
        index="System",
        columns="Method",
        values=field,
    ).reindex(
        index=SYSTEMS,
        columns=METHODS,
    ).to_numpy(dtype=float)


# Generate identical annotated and unannotated heatmaps.
def heatmap(
    values,
    colors,
    title,
    filename,
    kind,
    metric,
):

    for annotated in (True, False):

        fig, ax = plt.subplots(
            figsize=(
                6.4,
                max(5.0, 0.32 * len(SYSTEMS) + 2.5),
            )
        )

        if kind == "category":

            cmap = ListedColormap(COLORS)

            norm = BoundaryNorm(
                np.arange(-0.5, 6.5, 1),
                cmap.N,
            )

        elif kind == "rate":

            cmap = plt.get_cmap("YlGn").copy()
            cmap.set_bad(COLORS[0])

            norm = Normalize(
                vmin=0,
                vmax=100,
            )

        else:

            cmap = plt.get_cmap("Blues_r").copy()
            cmap.set_bad(COLORS[0])

            finite = values[np.isfinite(values)]

            if len(finite):

                lo = float(finite.min())
                hi = float(finite.max())

            else:

                lo, hi = 0.0, 1.0

            if lo == hi:

                lo -= 0.5
                hi += 0.5

            norm = Normalize(
                vmin=lo,
                vmax=hi,
            )

        im = ax.imshow(
            np.ma.masked_invalid(colors),
            cmap=cmap,
            norm=norm,
            interpolation="nearest",
            aspect="auto",
        )

        ax.set_xticks(
            np.arange(len(METHODS)),
            labels=METHODS,
        )

        ax.xaxis.tick_top()

        ax.set_yticks(
            np.arange(len(SYSTEMS)),
            labels=SYSTEMS,
        )

        ax.tick_params(
            axis="both",
            length=0,
            labelsize=10,
        )

        ax.set_title(
            title,
            fontsize=12,
            weight="bold",
            pad=20,
        )

        ax.set_xticks(
            np.arange(-0.5, len(METHODS), 1),
            minor=True,
        )

        ax.set_yticks(
            np.arange(-0.5, len(SYSTEMS), 1),
            minor=True,
        )

        ax.grid(
            which="minor",
            color="white",
            linewidth=1.4,
        )

        ax.tick_params(
            which="minor",
            bottom=False,
            left=False,
            top=False,
        )

        if annotated:

            for i, j in np.ndindex(values.shape):

                value = values[i, j]

                if not np.isfinite(value):

                    label = "SF"

                    rgb = matplotlib.colors.to_rgb(
                        COLORS[0]
                    )

                else:

                    label = (
                        f"{value:.1f}%"
                        if kind == "rate"
                        else f"{value:.4f}"
                    )

                    rgb = cmap(
                        norm(colors[i, j])
                    )[:3]

                luminance = np.dot(
                    rgb,
                    [0.2126, 0.7152, 0.0722],
                )

                ax.text(
                    j,
                    i,
                    label,
                    ha="center",
                    va="center",
                    fontsize=9,
                    color=(
                        "white"
                        if luminance < 0.48
                        else "#161616"
                    ),
                )

        if kind == "category":

            handles = [
                Patch(
                    facecolor=color,
                    edgecolor="none",
                    label=f"{name}: {interval}",
                )
                for color, name, interval
                in zip(
                    COLORS,
                    CLASSES,
                    RANGES[metric],
                )
            ]

            if metric == "Tanimoto":

                handles[-1].set_label(
                    "Fingerprint identity: 1.00"
                )

            ax.legend(
                handles=handles,
                loc="upper center",
                bbox_to_anchor=(0.5, -0.045),
                ncol=2,
                frameon=False,
                fontsize=8,
            )

        else:

            label = (
                "Successful molecules (%)"
                if kind == "rate"
                else "Best FMS score (lower is better)"
            )

            fig.colorbar(
                im,
                ax=ax,
                shrink=0.8,
                pad=0.04,
                label=label,
            )

            if np.isnan(values).any():

                ax.legend(
                    handles=[
                        Patch(
                            facecolor=COLORS[0],
                            label="Sampling failure (SF)",
                        )
                    ],
                    loc="upper center",
                    bbox_to_anchor=(0.5, -0.04),
                    frameon=False,
                    fontsize=9,
                )

        suffix = (
            "_With_Scores"
            if annotated
            else "_Without_Scores"
        )

        fig.tight_layout()

        for extension in ("pdf", "png"):

            fig.savefig(
                filename.parent
                / f"{filename.name}{suffix}.{extension}",
                dpi=300,
                bbox_inches="tight",
            )

        plt.close(fig)


def analyze_growth(score, cases):

    rows = []
    sweep_rows = []

    for system in SYSTEMS:

        for method in METHODS:

            d = cases[system][method]

            n = len(d)

            native = d.Similarity.to_numpy(dtype=float)
            tan = d.Tanimoto.to_numpy(dtype=float)

            # Identify the best molecule across the complete population.
            best_native = (
                float(
                    native.max()
                    if score == "VOL"
                    else native.min()
                )
                if n
                else np.nan
            )

            best_tan = (
                float(tan.max())
                if n
                else np.nan
            )

            tan_count = int(
                hit(
                    tan,
                    "Tanimoto",
                    PRIMARY["Tanimoto"],
                ).sum()
            )

            native_count = (
                int(
                    hit(
                        native,
                        score,
                        PRIMARY[score],
                    ).sum()
                )
                if score in PRIMARY
                else np.nan
            )

            # Joint success requires the same molecule to meet both thresholds.
            joint = (
                int(
                    (
                        hit(
                            tan,
                            "Tanimoto",
                            PRIMARY["Tanimoto"],
                        )
                        & hit(
                            native,
                            score,
                            PRIMARY[score],
                        )
                    ).sum()
                )
                if score in PRIMARY
                else np.nan
            )

            native_class = (
                class_name(
                    best_native,
                    score,
                    n,
                )
                if score in CUTS
                else (
                    "Sampling failure"
                    if n == 0
                    else "Uncalibrated FMS"
                )
            )

            rows.append({
                "System": system,
                "Growth_Score": score,
                "Method": method,
                "Completed_Molecules": n,
                "Best_Similarity": best_native,
                "Similarity_Class": native_class,
                "Similarity_Success_Count": native_count,
                "Similarity_Success_Percent": (
                    100 * native_count / n
                    if n else np.nan
                ),
                "Best_Tanimoto": best_tan,
                "Tanimoto_Class": class_name(
                    best_tan,
                    "Tanimoto",
                    n,
                ),
                "Tanimoto_Success_Count": tan_count,
                "Tanimoto_Success_Percent": (
                    100 * tan_count / n
                    if n else np.nan
                ),
                "Joint_Success_Count": joint,
                "Joint_Success_Percent": (
                    100 * joint / n
                    if n else np.nan
                ),
            })

            metrics = [
                ("Tanimoto", tan)
            ]

            if score in SWEEPS:

                metrics.append(
                    (score, native)
                )

            for metric, values in metrics:

                for threshold in SWEEPS[metric]:

                    successes = int(
                        hit(
                            values,
                            metric,
                            threshold,
                        ).sum()
                    )

                    sweep_rows.append({
                        "System": system,
                        "Growth_Score": score,
                        "Method": method,
                        "Metric": metric,
                        "Threshold": threshold,
                        "Completed_Molecules": n,
                        "Successful_Molecules": successes,
                        "Successful_System": int(
                            successes > 0
                        ),
                        "Sampling_Failure": int(
                            n == 0
                        ),
                    })

    table = pd.DataFrame(rows)

    sweeps = pd.DataFrame(sweep_rows)

    folder = (
        OUT / "Combined" / score / "Heatmaps"
    )

    folder.mkdir(
        parents=True,
        exist_ok=True,
    )

    table.to_csv(
        folder / "System_Recovery.csv",
        index=False,
    )

    sweeps.to_csv(
        folder / "Threshold_Sweep_By_System.csv",
        index=False,
    )

    summary = sweeps.groupby(
        [
            "Growth_Score",
            "Metric",
            "Threshold",
            "Method",
        ],
        as_index=False,
    ).agg(
        Systems=("System", "size"),
        Successful_Systems=(
            "Successful_System",
            "sum",
        ),
        Sampling_Failures=(
            "Sampling_Failure",
            "sum",
        ),
        Completed_Molecules=(
            "Completed_Molecules",
            "sum",
        ),
        Successful_Molecules=(
            "Successful_Molecules",
            "sum",
        ),
    )

    summary["System_Success_Percent"] = (
        100
        * summary.Successful_Systems
        / summary.Systems
    )

    summary["Molecule_Success_Percent"] = (
        100
        * summary.Successful_Molecules
        / summary.Completed_Molecules.replace(
            0,
            np.nan,
        )
    )

    summary.to_csv(
        folder / "Threshold_Sweep_Summary.csv",
        index=False,
    )

    # Generate best-score and recovery-rate heatmaps.
    for metric, field, rate in [

        (
            "Tanimoto",
            "Best_Tanimoto",
            "Tanimoto_Success_Percent",
        ),

        (
            score,
            "Best_Similarity",
            "Similarity_Success_Percent",
        ),

    ]:

        values = matrix(
            table,
            field,
        )

        if metric in CUTS:

            ranks = np.zeros_like(values)

            for i, j in np.ndindex(values.shape):

                if np.isfinite(values[i, j]):

                    ranks[i, j] = category(
                        values[i, j],
                        metric,
                        1,
                    )

            heatmap(
                values,
                ranks,
                f"{score}-guided construction\n"
                f"Best {metric} recovery",
                folder / f"Best_{metric}",
                "category",
                metric,
            )

            rates = matrix(
                table,
                rate,
            )

            heatmap(
                rates,
                rates,
                f"{score}-guided construction\n"
                f"{metric} recovery rate",
                folder / f"{metric}_Recovery_Rate",
                "rate",
                metric,
            )

        else:

            heatmap(
                values,
                values,
                f"{score}-guided construction\n"
                "Best FMS score (uncalibrated)",
                folder / "Best_FMS",
                "continuous",
                metric,
            )

    print(
        f"PASS: {folder}",
        flush=True,
    )


def main():

    # Validate all requested populations before plotting.
    cases = {
        score: {
            system: scores_for(system, score)
            for system in SYSTEMS
        }
        for score in SCORES
    }

    for score in SCORES:

        analyze_growth(
            score,
            cases[score],
        )

    print(
        "All recovery heatmaps completed.",
        flush=True,
    )


if __name__ == "__main__":

    main()
