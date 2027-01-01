#!/usr/bin/env python3

import argparse
import json
import math
import os
import re

from pathlib import Path

import numpy as np
import pandas as pd

from scipy.stats import gaussian_kde

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path(os.environ["RESULT_ROOT"])
OUT = Path(os.environ["ANALYSIS_ROOT"])
LIB = Path(os.environ["LIBRARY_ROOT"])

SYSTEMS = os.environ["SYSTEMS"].split()
SCORES = os.environ["SCORES"].split()

METHODS = ("DRef", "WRef")

PCTS = [
    int(p) for p in
    os.environ["TOP_PERCENTAGES"].split()
]

TOP_N = int(os.environ["TOP_N"])

KEYS = {
    "HMS": "Hungarian_Matching_Similarity_Score",
    "FMS": "Pharmacophore_Score",
    "VOL": "Property_Volume_Score",
}

SIGN = {
    "HMS": 1,
    "FMS": 1,
    "VOL": -1,
}

METRICS = (
    "Similarity",
    "Grid",
    "Descriptor",
    "Tanimoto",
)

STAGES = (
    "Similarity",
    "Combined",
    "Tanimoto",
)

COLORS = {
    "DRef": "#d64c88",
    "WRef": "#2457bf",
}

STYLES = {
    "DRef": ":",
    "WRef": "-",
}

PATTERN = re.compile(
    r"^\s*#{3,}\s*([^\s:]+)\s*:\s*(\S+)"
)

COLUMNS = [
    "System",
    "Score",
    "Method",
    "Molecule_ID",
    "Original_Index",
    "Original_Name",
    *METRICS,
    "MW",
    "Reference_MW",
    "MW_Delta",
]


def require(path):

    if not path.is_file():
        raise RuntimeError(f"Missing file: {path}")

    return path


# Read native DOCK MOL2 score annotations.
def read_scores(path, fields):

    records = {}
    metadata = {}

    with require(path).open() as handle:

        for line in handle:

            match = PATTERN.match(line)

            if match:
                metadata[match[1]] = match[2]

            if line.strip() != "@<TRIPOS>MOLECULE":
                continue

            identifier = next(handle).strip()

            if identifier in records:
                raise RuntimeError(
                    f"Duplicate molecule: {path}: {identifier}"
                )

            try:

                values = {
                    key: float(metadata[key])
                    for key in fields
                }

            except (KeyError, ValueError) as exc:

                raise RuntimeError(
                    f"{path}: {identifier}: {exc}; "
                    f"available fields={sorted(metadata)}"
                ) from exc

            if not all(map(math.isfinite, values.values())):

                raise RuntimeError(
                    f"Nonfinite scores: {path}: {identifier}"
                )

            records[identifier] = values
            metadata = {}

    return pd.DataFrame.from_dict(
        records,
        orient="index",
        columns=fields,
    )


# Join independent rescoring calculations by molecule ID.
def load_case(system, score, method):

    case = ROOT / system / score / method

    require(case / ".denovo.done")
    require(case / ".rescore.done")

    n = int(
        require(case / ".denovo.count").read_text()
    )

    if n < 0:
        raise RuntimeError(f"Invalid molecule count: {case}")

    mapping = pd.read_csv(
        require(case / "molecule_ids.tsv"),
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    expected = {
        f"M{i:09d}" for i in range(1, n + 1)
    }

    if len(mapping) != n or set(mapping.Molecule_ID) != expected:

        raise RuntimeError(
            f"Invalid molecule ID map: {case}"
        )

    for stage in STAGES:

        require(case / "Rescore" / stage / ".done")

    if n == 0:

        for stage in STAGES:
            require(case / "Rescore" / stage / ".empty")

        return pd.DataFrame(columns=COLUMNS)

    key = KEYS[score]

    fields = {
        "Similarity": [
            key,
            "Descriptor_Score",
        ],
        "Combined": [
            key,
            "Descriptor_Score",
            "Grid_Score",
            "Molecular_Weight",
        ],
        "Tanimoto": [
            "Tanimoto_Score",
            "Descriptor_Score",
        ],
    }

    tables = {}

    for stage in STAGES:

        folder = case / "Rescore" / stage

        if (folder / ".empty").exists():
            raise RuntimeError(f"Unexpected .empty: {folder}")

        table = read_scores(
            folder / "Rescored_ranked.mol2",
            fields[stage],
        )

        if len(table) != n or set(table.index) != expected:

            raise RuntimeError(
                f"Molecule IDs or counts differ: {folder}"
            )

        tables[stage] = table.sort_index()

    s, c, t = (
        tables[stage] for stage in STAGES
    )

    sign = SIGN[score]

    # Validate the unit-weight descriptor equations.
    equations = {
        "Similarity descriptor": (
            s.Descriptor_Score,
            sign * s[key],
        ),
        "Combined descriptor": (
            c.Descriptor_Score,
            c.Grid_Score + sign * c[key],
        ),
        "Full-reference similarity": (
            s[key],
            c[key],
        ),
        "Tanimoto descriptor": (
            t.Descriptor_Score,
            -t.Tanimoto_Score,
        ),
    }

    for label, (a, b) in equations.items():

        if not np.allclose(a, b, atol=0.08, rtol=0):

            raise RuntimeError(
                f"{case}: {label} validation failed"
            )

    bounded = [t.Tanimoto_Score]

    if score == "VOL":
        bounded.append(s[key])

    if any(
        ((v < -1e-6) | (v > 1 + 1e-6)).any()
        for v in bounded
    ):
        raise RuntimeError(f"Score outside [0,1]: {case}")

    preparation = json.loads(
        require(
            LIB / system / "preparation.json"
        ).read_text()
    )

    ref = float(
        preparation["Statistics"]["Reference_MW"]
    )

    if (
        not math.isfinite(ref)
        or ref <= 0
        or (c.Molecular_Weight <= 0).any()
    ):
        raise RuntimeError(f"Invalid molecular weight: {case}")

    data = pd.DataFrame({
        "Similarity": s[key],
        "Grid": c.Grid_Score,
        "Descriptor": c.Descriptor_Score,
        "Tanimoto": t.Tanimoto_Score,
        "MW": c.Molecular_Weight,
    })

    data = data.rename_axis(
        "Molecule_ID"
    ).reset_index()

    data = data.merge(
        mapping,
        on="Molecule_ID",
        validate="one_to_one",
    )

    data = data.assign(
        System=system,
        Score=score,
        Method=method,
        Reference_MW=ref,
        MW_Delta=data.MW - ref,
    )

    return data[COLUMNS]


def concatenate(frames):

    nonempty = [frame for frame in frames if len(frame)]

    if nonempty:
        return pd.concat(nonempty, ignore_index=True)

    return frames[0].iloc[:0].copy()


# Rank using the correct direction of optimization.
def rank(data, ranking, score):

    ascending = (
        ranking == "Descriptor"
        or (
            ranking == "Similarity"
            and SIGN[score] == 1
        )
    )

    return data.sort_values(
        [ranking, "Molecule_ID"],
        ascending=[ascending, True],
    ).reset_index(drop=True)


def select(pair, ranking, score, percentage=None):

    ranked = {
        method: rank(pair[method], ranking, score)
        for method in METHODS
    }

    n_equal = min(
        TOP_N,
        *(len(ranked[method]) for method in METHODS),
    )

    selected = []

    for method in METHODS:

        if percentage is None:

            n = n_equal

        else:

            n = math.ceil(
                len(ranked[method]) * percentage / 100
            )

        data = ranked[method].head(n).copy()

        data["Rank"] = np.arange(1, len(data) + 1)

        selected.append(data)

    return concatenate(selected)


# Give equal contribution to each system in pooled KDEs.
def weights(frame, balanced):

    if not balanced:

        return np.ones(len(frame)) / len(frame)

    counts = frame.groupby(
        "System"
    )["Molecule_ID"].transform("size").to_numpy()

    return 1.0 / (
        frame.System.nunique() * counts
    )


def labels(score):

    direction = (
        "lower" if SIGN[score] == 1 else "higher"
    )

    return {
        "Similarity": f"{score} Score ({direction} is better)",
        "Grid": "Grid Score",
        "Descriptor": "Descriptor Score",
        "Tanimoto": "Tanimoto Similarity",
        "MW": "Molecular Weight (Da)",
        "MW_Delta": "MW - Reference MW (Da)",
    }


# Use a common bandwidth for the two distributions.
def draw(ax, frame, metric, score, balanced=False):

    arrays = {}

    for method in METHODS:

        group = frame[frame.Method == method]

        if len(group):

            arrays[method] = (
                group[metric].to_numpy(dtype=float),
                weights(group, balanced),
            )

    ax.set_xlabel(labels(score)[metric])
    ax.set_ylabel("Probability Density")
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.12)

    if not arrays:

        ax.text(
            0.5, 0.5,
            "No selected molecules",
            ha="center",
            va="center",
            transform=ax.transAxes,
        )

        return

    x_all = np.concatenate([
        values for values, w in arrays.values()
    ])

    w_all = np.concatenate([
        w / len(arrays)
        for values, w in arrays.values()
    ])

    mean = np.average(x_all, weights=w_all)

    sigma = np.sqrt(
        np.average(
            (x_all - mean) ** 2,
            weights=w_all,
        )
    )

    bandwidth = sigma * (
        1 / np.sum(w_all ** 2)
    ) ** (-0.2)

    bounded = (
        metric == "Tanimoto"
        or (
            metric == "Similarity"
            and score == "VOL"
        )
    )

    if bounded:

        x = np.linspace(0, 1, 600)

    else:

        padding = max(
            4 * bandwidth,
            0.05 * np.ptp(x_all),
            0.001,
        )

        x = np.linspace(
            x_all.min() - padding,
            x_all.max() + padding,
            600,
        )

    for method in METHODS:

        if method not in arrays:

            ax.plot(
                [], [],
                color=COLORS[method],
                linestyle=STYLES[method],
                label=f"{method} (n=0)",
            )

            continue

        values, w = arrays[method]

        label = f"{method} (n={len(values):,})"

        if (
            len(values) < 2
            or np.ptp(values) < 1e-12
            or bandwidth < 1e-12
        ):

            ax.axvline(
                values[0],
                color=COLORS[method],
                linestyle=STYLES[method],
                linewidth=2,
                label=label + "; constant",
            )

            continue

        sd = float(
            np.sqrt(
                np.cov(
                    values,
                    aweights=w,
                    ddof=1,
                )
            )
        )

        kde = gaussian_kde(
            values,
            weights=w,
            bw_method=bandwidth / sd,
        )

        density = kde(x)

        # Reflect bounded similarity densities at 0 and 1.
        if bounded:

            density += kde(-x) + kde(2 - x)

        ax.plot(
            x,
            density,
            color=COLORS[method],
            linestyle=STYLES[method],
            linewidth=2.2,
            label=label,
        )

        order = np.argsort(values)

        median = np.interp(
            0.5,
            np.cumsum(w[order]) - 0.5 * w[order],
            values[order],
        )

        ax.axvline(
            median,
            color=COLORS[method],
            linestyle="--",
            alpha=0.55,
            linewidth=1,
        )

    ax.legend(frameon=False, fontsize=9)


def save(fig, path):

    fig.tight_layout(rect=(0, 0, 1, 0.95))

    fig.savefig(
        path.with_suffix(".pdf")
    )

    fig.savefig(
        path.with_suffix(".png"),
        dpi=300,
    )

    plt.close(fig)


# Publication-style four-panel density plots.
def density(frame, score, title, path, balanced=False):

    fig, axes = plt.subplots(
        2, 2,
        figsize=(10.5, 8),
    )

    for ax, metric in zip(axes.flat, METRICS):

        draw(
            ax,
            frame,
            metric,
            score,
            balanced,
        )

    fig.suptitle(title, fontsize=13)

    save(fig, path)


def mw_plot(frame, score, path, balanced=False):

    fig, ax = plt.subplots(figsize=(7, 5))

    metric = "MW_Delta" if balanced else "MW"

    draw(
        ax,
        frame,
        metric,
        score,
        balanced,
    )

    if balanced:

        ax.axvline(
            0,
            color="black",
            linewidth=1,
            alpha=0.65,
        )

    elif len(frame):

        ax.axvline(
            frame.Reference_MW.iloc[0],
            color="black",
            linewidth=1,
            label="Reference MW",
        )

        ax.legend(frameon=False)

    fig.suptitle(
        f"{score}: Molecular Weight Distribution"
    )

    save(fig, path)


def write(frame, path):

    path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    frame.to_csv(
        path,
        index=False,
        float_format="%.8g",
    )


def selections():

    for ranking in (
        "Similarity",
        "Descriptor",
        "Tanimoto",
    ):

        if ranking != "Tanimoto":

            for pct in PCTS:

                yield (
                    ranking,
                    f"Top_{pct}_Percent",
                    pct,
                )

        yield (
            ranking,
            f"Top_{TOP_N}_Matched",
            None,
        )


def summarize(frame, score, ranking, tag, system):

    rows = []

    for method in METHODS:

        group = frame[frame.Method == method]

        for metric in (
            *METRICS,
            "MW",
            "MW_Delta",
        ):

            values = group[metric].astype(float)

            rows.append({
                "System": system,
                "Score": score,
                "Ranking": ranking,
                "Selection": tag,
                "Method": method,
                "Metric": metric,
                "Count": len(values),
                "Mean": values.mean(),
                "Median": values.median(),
                "SD": values.std(ddof=1),
                "Min": values.min(),
                "Max": values.max(),
            })

    return rows


# Identify the best-scoring and most similar molecules.
def tan_best(pair, score):

    rows = []

    for method in METHODS:

        data = pair[method]

        if data.empty:
            continue

        by_sim = rank(data, "Similarity", score)
        by_desc = rank(data, "Descriptor", score)
        by_tan = rank(data, "Tanimoto", score)

        n20 = math.ceil(0.20 * len(data))

        best_tan_sim = rank(
            by_sim.head(n20),
            "Tanimoto",
            score,
        )

        best_tan_desc = rank(
            by_desc.head(n20),
            "Tanimoto",
            score,
        )

        candidates = [
            ("Best_Similarity", by_sim),
            ("Best_Descriptor", by_desc),
            ("Best_Tanimoto", by_tan),
            ("Best_TAN_Within_Top20_Similarity", best_tan_sim),
            ("Best_TAN_Within_Top20_Descriptor", best_tan_desc),
        ]

        for name, ranked in candidates:

            row = ranked.iloc[0].to_dict()

            row.update(
                Criterion=name,
                Total=len(data),
                TAN_1_Records=int(
                    np.isclose(
                        data.Tanimoto,
                        1,
                        atol=1e-8,
                        rtol=0,
                    ).sum()
                ),
            )

            rows.append(row)

    return rows


def analyze_score(
    score,
    systems,
    combined,
    validate_only,
):

    pairs = {}

    for system in systems:

        pairs[system] = {
            method: load_case(system, score, method)
            for method in METHODS
        }

        counts = ", ".join(
            f"{method}={len(pairs[system][method])}"
            for method in METHODS
        )

        print(
            f"PASS {system}/{score}: {counts}",
            flush=True,
        )

    if validate_only:
        return

    totals = []
    all_stats = []
    all_best = []

    pooled = {
        item[:2]: []
        for item in selections()
    }

    for system, pair in pairs.items():

        base = (
            OUT / "Individual" / system / score
        )

        base.mkdir(
            parents=True,
            exist_ok=True,
        )

        all_data = concatenate(
            list(pair.values())
        )

        write(
            all_data,
            base / "All_Molecules.csv",
        )

        mw_plot(
            all_data,
            score,
            base / "MW_Distribution",
        )

        best = tan_best(pair, score)

        best_columns = COLUMNS + [
            "Criterion",
            "Total",
            "TAN_1_Records",
        ]

        write(
            pd.DataFrame(
                best,
                columns=best_columns,
            ),
            base / "Best_Molecules.csv",
        )

        all_best.extend(best)

        stats = []

        for ranking, tag, pct in selections():

            selected = select(
                pair,
                ranking,
                score,
                pct,
            )

            folder = base / (
                ranking + "_Ranked"
            )

            write(
                selected,
                folder / (tag + ".csv"),
            )

            title = (
                f"{system} | {score} | "
                f"{ranking}-ranked | "
                f"{tag.replace('_', ' ')}"
            )

            density(
                selected,
                score,
                title,
                folder / tag,
            )

            stats.extend(
                summarize(
                    selected,
                    score,
                    ranking,
                    tag,
                    system,
                )
            )

            counts = {
                method: int(
                    (selected.Method == method).sum()
                )
                for method in METHODS
            }

            included = all(counts.values())

            totals.append({
                "System": system,
                "Ranking": ranking,
                "Selection": tag,
                "DRef_Total": len(pair["DRef"]),
                "WRef_Total": len(pair["WRef"]),
                "DRef_Selected": counts["DRef"],
                "WRef_Selected": counts["WRef"],
                "Included_in_Pooled": included,
            })

            if included:

                pooled[(ranking, tag)].append(
                    selected
                )

        write(
            pd.DataFrame(stats),
            base / "Summary_Statistics.csv",
        )

        all_stats.extend(stats)

        print(
            f"Individual analysis complete: {system}/{score}",
            flush=True,
        )

    if not combined:
        return

    # Cross-system analyses remain score-specific.
    base = OUT / "Combined" / score

    base.mkdir(
        parents=True,
        exist_ok=True,
    )

    write(
        pd.DataFrame(totals),
        base / "Selection_Counts.csv",
    )

    write(
        pd.DataFrame(
            all_best,
            columns=COLUMNS + [
                "Criterion",
                "Total",
                "TAN_1_Records",
            ],
        ),
        base / "Best_Molecules_By_System.csv",
    )

    stats = pd.DataFrame(all_stats)

    write(
        stats,
        base / "System_Statistics.csv",
    )

    for (ranking, tag), frames in pooled.items():

        if not frames:

            print(
                f"No paired systems: {score}/{ranking}/{tag}"
            )

            continue

        frame = pd.concat(
            frames,
            ignore_index=True,
        )

        folder = base / (
            ranking + "_Ranked"
        )

        write(
            frame,
            folder / (tag + ".csv"),
        )

        nsys = frame.System.nunique()

        title = (
            f"{score} | {ranking}-ranked | "
            f"{tag.replace('_', ' ')} | "
            f"{nsys}/{len(systems)} systems"
        )

        density(
            frame,
            score,
            title,
            folder / tag,
            balanced=True,
        )

        if (
            ranking == "Similarity"
            and tag == "Top_100_Percent"
        ):

            mw_plot(
                frame,
                score,
                base / "MW_Delta_Distribution",
                balanced=True,
            )

    # Calculate paired system-level performance.
    paired = stats.pivot(
        index=[
            "System",
            "Score",
            "Ranking",
            "Selection",
            "Metric",
        ],
        columns="Method",
        values="Median",
    ).reset_index()

    paired.columns.name = None

    paired = paired.dropna(
        subset=list(METHODS)
    ).copy()

    paired["DRef_minus_WRef"] = (
        paired.DRef - paired.WRef
    )

    directions = {
        "Similarity": -SIGN[score],
        "Grid": -1,
        "Descriptor": -1,
        "Tanimoto": 1,
    }

    paired["Favorable_Delta"] = (
        paired.DRef_minus_WRef
        * paired.Metric.map(directions)
    )

    write(
        paired,
        base / "Paired_System_Medians.csv",
    )

    performance = paired.dropna(
        subset=["Favorable_Delta"]
    ).copy()

    performance["DRef_win"] = (
        performance.Favorable_Delta > 1e-8
    )

    performance["WRef_win"] = (
        performance.Favorable_Delta < -1e-8
    )

    performance["Tie"] = ~(
        performance.DRef_win
        | performance.WRef_win
    )

    summary = performance.groupby(
        [
            "Ranking",
            "Selection",
            "Metric",
        ],
        as_index=False,
    ).agg(
        Systems=("System", "size"),
        DRef_Wins=("DRef_win", "sum"),
        WRef_Wins=("WRef_win", "sum"),
        Ties=("Tie", "sum"),
        Median_Favorable_Delta=(
            "Favorable_Delta",
            "median",
        ),
    )

    write(
        summary,
        base / "Cross_System_Comparison.csv",
    )

    print(
        f"Combined analysis complete: {score}",
        flush=True,
    )


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "systems",
        nargs="*",
        default=["all"],
    )

    parser.add_argument(
        "--validate-only",
        action="store_true",
    )

    args = parser.parse_args()

    systems = (
        SYSTEMS
        if args.systems in ([], ["all"])
        else args.systems
    )

    if (
        not set(systems) <= set(SYSTEMS)
        or len(systems) != len(set(systems))
    ):

        parser.error("Unknown or duplicated system")

    if (
        not PCTS
        or sorted(set(PCTS)) != PCTS
        or not all(0 < p <= 100 for p in PCTS)
        or TOP_N < 1
    ):

        parser.error("Invalid analysis thresholds")

    # Ensure all requested rescoring cases are ready.
    for system in systems:

        for score in SCORES:

            for method in METHODS:

                require(
                    ROOT / system / score / method
                    / ".rescore.done"
                )

    for score in SCORES:

        analyze_score(
            score,
            systems,
            set(systems) == set(SYSTEMS),
            args.validate_only,
        )

    print(
        "Analysis validation complete."
        if args.validate_only
        else "All analyses completed.",
        flush=True,
    )


if __name__ == "__main__":

    main()
