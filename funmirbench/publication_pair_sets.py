"""Aggregate comparable FPS, IPS and predictor-specific ranking results.

The existing FPS report remains the primary coverage-aware evaluation. These
additional summaries separate score quality from coverage; they never redefine
the experimental labels or the full benchmark gene universe.
"""
from __future__ import annotations

import pathlib

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from funmirbench.plots import draw_box, drawn_tools, save, tool_colors
from funmirbench.subreport_metrics import UNIVERSES, masks, threshold_curves, top_weights, weighted_cdf

PAIR_SET_NAMES = {
    "fps": "Full Pair Set (FPS)",
    "ips": "Intersection Pair Set (IPS)",
    "own_scored": "Predictor-specific pairs",
}
PRIMARY_METRICS = (
    ("auroc_d05", "AUROC", 0.5),
    ("spearman_shrunk", "Spearman rho", 0.0),
    ("spearman_above_decoys_shrunk", "Spearman rho above decoys", 0.0),
)
ORIGINAL_METRICS = (
    ("average_precision_d05", "Average precision", None),
    ("top_effect_median_shrunk", "Median top-ranked effect", 0.0),
)
STRATIFIED_METRICS = (
    ("auroc_within_tenths_d05", "AUROC within expression tenths", 0.5),
    ("spearman_within_tenths_shrunk", "Spearman within expression tenths", 0.0),
)
SUMMARY_METRICS = tuple(metric for metric, _, _ in
                        (*PRIMARY_METRICS, *ORIGINAL_METRICS, *STRATIFIED_METRICS))


def response_and_top_metrics(table: pd.DataFrame, ranking: pd.Series, *,
                             min_per_state: int, top_n: int) -> dict:
    """AP on labelled genes; top-effect median on a fixed prediction budget.

    The top budget counts all selected pairs, then excludes unusable effects
    from the median. Fractional weights at the cutoff prevent gene ordering
    from deciding the result. A set smaller than the budget has no top-N
    metric, rather than silently changing the prediction budget.
    """
    s = ranking.reindex(table.index)
    states = table.state_d05.to_numpy()
    pos = states == "responsive"
    neg = states == "no_response_above_margin"
    labelled = pos | neg
    n_pos, n_neg = int(pos.sum()), int(neg.sum())
    ap = np.nan
    if min(n_pos, n_neg) >= min_per_state:
        curve = threshold_curves(s.to_numpy(float)[labelled], pos[labelled])
        recall = curve.recall.to_numpy()
        ap = float(np.sum(np.diff(np.r_[0.0, recall]) * curve.precision.to_numpy()))
    prevalence = n_pos / (n_pos + n_neg) if n_pos + n_neg else np.nan
    effect = table.oriented_logFC_shrunk.to_numpy(float)
    eligible = table.eligible.to_numpy(bool) & np.isfinite(effect)
    effect_median, eligible_weight = np.nan, np.nan
    if len(s) >= top_n:
        weights = top_weights(s, top_n).to_numpy(float)
        weights[~eligible] = 0.0
        eligible_weight = float(weights.sum())
        cdf = weighted_cdf(effect, weights)
        if not cdf.empty:
            effect_median = float(cdf.loc[cdf.cdf >= 0.5 - 1e-12, "effect"].iloc[0])
    return {"average_precision_d05": ap, "responsive_prevalence": prevalence,
            "n_unresolved": int((states == "unresolved").sum()),
            "n_usable": int((eligible & np.isfinite(s.to_numpy(float))).sum()),
            "top_effect_budget": top_n,
            "top_effect_eligible_weight": eligible_weight,
            "top_effect_median_shrunk": effect_median}


def collect_pair_set_metrics(table, raw, rankings, decoys, fps_records, fps_above, *,
                             min_per_state, top_n, score_metrics, spearman_above_decoys):
    """Reuse the benchmark's FPS implementation for all restricted rankings.

    Decoys and cognate scores are compared on the *same cognate-selected* set.
    A missing decoy score ranks last, not a reason to change that set. Bins
    are inherited from the full comparison rather than recomputed by predictor.
    """
    rows = []
    est = table.eligible.to_numpy(bool)
    effects = table.oriented_logFC_shrunk.to_numpy(float)
    for pair_set in UNIVERSES:
        for tool, ranking in rankings.items():
            selected = masks(raw, tool, pair_set)
            sub = table.loc[selected]
            if pair_set == "fps":
                record = dict(fps_records[tool])
                above = fps_above[tool]
            else:
                record = dict(fps_records[tool])
                record.update(score_metrics(ranking, sub, min_per_state=min_per_state))
                usable = selected & est & np.isfinite(effects)
                above = spearman_above_decoys(
                    ranking.to_numpy(float)[usable],
                    [d.to_numpy(float)[usable] for d in decoys[tool]], effects[usable],
                )
            record.update(pair_set=pair_set, n_genes=len(sub),
                          n_scored=int((selected & raw[tool].notna().to_numpy()).sum()),
                          pair_fraction=len(sub) / len(table),
                          spearman_above_decoys_shrunk=above)
            record.update(response_and_top_metrics(sub, ranking, min_per_state=min_per_state, top_n=top_n))
            # "coverage" in the legacy FPS file is relative to the full genome.
            # Here it remains the fraction scored within the selected universe.
            record["coverage"] = record["n_scored"] / len(sub) if len(sub) else np.nan
            rows.append(record)
    return rows


def matched_experiments(per: pd.DataFrame, metric: str, tool_ids: list[str]) -> list[str]:
    """Comparisons with a defined metric for every method in every pair set."""
    wide = per.pivot(index="experiment_id", columns=["pair_set", "predictor"], values=metric)
    expected = pd.MultiIndex.from_product([UNIVERSES, tool_ids], names=["pair_set", "predictor"])
    wide = wide.reindex(columns=expected)
    return list(wide.index[wide.notna().all(axis=1)])


def summarize(per, tool_ids, *, bootstrap, seed, group_bootstrap):
    rows = []
    for metric in SUMMARY_METRICS:
        matched = matched_experiments(per, metric, tool_ids)
        for scope, data in (("available", per), ("matched_comparisons", per[per.experiment_id.isin(matched)])):
            for pair_set in UNIVERSES:
                subset = data[data.pair_set == pair_set]
                for tool in tool_ids:
                    sub = subset[subset.predictor == tool]
                    v = sub[metric]
                    lo, hi = group_bootstrap(v, sub.dependency_group, n=bootstrap,
                                             rng=np.random.default_rng(seed + 1))
                    rows.append({"scope": scope, "pair_set": pair_set, "predictor": tool, "metric": metric,
                                 "mean": v.mean(), "ci95_low": lo, "ci95_high": hi,
                                 "n_comparisons": int(v.notna().sum()),
                                 "n_groups": int(sub.dependency_group[v.notna()].nunique())})
    return pd.DataFrame(rows)


def winners(per, tool_ids, metric):
    """Count wins only when every predictor has the metric; share exact ties."""
    wide = per.pivot(index="experiment_id", columns="predictor", values=metric).reindex(columns=tool_ids)
    wide = wide.dropna(how="any")
    counts = pd.Series(0.0, index=tool_ids)
    if not wide.empty:
        tied = wide.eq(wide.max(axis=1), axis=0)
        counts = tied.div(tied.sum(axis=1), axis=0).sum(axis=0)
    return counts, len(wide)


def winner_table(per, tool_ids):
    rows = []
    for metric in SUMMARY_METRICS:
        matched = matched_experiments(per, metric, tool_ids)
        for scope, data in (("within_pair_set", per), ("matched_comparisons", per[per.experiment_id.isin(matched)])):
            for pair_set in UNIVERSES:
                counts, n = winners(data[data.pair_set == pair_set], tool_ids, metric)
                for tool, count in counts.items():
                    rows.append({"scope": scope, "pair_set": pair_set, "metric": metric,
                                 "predictor": tool, "wins": count, "n_comparisons": n})
    return pd.DataFrame(rows)


def metric_limits(per, metrics):
    """Use identical axes across pair-set figures; include the null where defined."""
    limits = {}
    for metric, _, null in metrics:
        vals = per[metric].dropna().to_numpy(float)
        vals = vals[np.isfinite(vals)]
        if null is not None:
            vals = np.append(vals, null)
        if len(vals):
            lo, hi = vals.min(), vals.max()
            pad = max(0.025, (hi - lo) * 0.07)
            limits[metric] = (lo - pad, hi + pad)
    return limits


def draw_ranked_first(ax, per, tools, colors, metrics):
    for i, (metric, label, _) in enumerate(metrics):
        counts, n = winners(per, tools, metric)
        left = 0.0
        for tool, count in counts.items():
            if count > 0 and n:
                width = count / n
                ax.barh(i, width, left=left, height=0.46, color=colors[tool], alpha=0.72,
                        edgecolor="white", linewidth=1)
                if width >= 0.07:
                    ax.text(left + width / 2, i, f"{count:g}", ha="center", va="center", fontsize=10)
                left += width
        if n == 0:
            ax.text(.5, i, "No common comparisons", ha="center", va="center", fontsize=10, color="#666666")
        ax.text(0.0, i - .29, f"{label} (n={n})", ha="left", va="bottom", fontsize=10)
    ax.set(xlim=(0, 1), ylim=(len(metrics)-.5, -.60), xticks=[], yticks=[])
    ax.spines[:].set_visible(False)


def plot_ranking(per, tools, out, *, metrics, stem_suffix, ncols=2):
    """One same-scale figure per pair set; explicit counts and chance references."""
    labels = drawn_tools(tools)
    tool_ids = list(labels)
    colors = tool_colors(tool_ids)
    limits = metric_limits(per, metrics)
    nrows = int(np.ceil((len(metrics) + 1) / ncols))
    for pair_set in UNIVERSES:
        sub = per[per.pair_set == pair_set]
        fig = plt.figure(figsize=(7.1*ncols, 4.3*nrows))
        grid = fig.add_gridspec(nrows, ncols)
        axes = [fig.add_subplot(grid[i//ncols, i%ncols]) for i in range(len(metrics))]
        # The fifth panel of the original-style plot spans both columns.
        if len(metrics) % ncols == 0:
            axes.append(fig.add_subplot(grid[-1, :]))
        else:
            axes.append(fig.add_subplot(grid[len(metrics)//ncols, len(metrics)%ncols:]))
        fig.suptitle(PAIR_SET_NAMES[pair_set], fontsize=21, fontweight="bold", y=.98)
        for ax, (metric, label, null) in zip(axes, metrics):
            if metric == "top_effect_median_shrunk":
                budget = int(per.top_effect_budget.iloc[0])
                label = f"Top {budget} median effect"
            ax.set_title(label, fontsize=17, fontweight="bold", pad=10)
            draw_box(ax, sub, tool_ids, colors, metric)
            if null is not None:
                ax.axhline(null, color="#9CA3AF", linewidth=1, linestyle="--", zorder=0)
            if metric in limits:
                ax.set_ylim(*limits[metric])
            counts = [int(sub.loc[sub.predictor == t, metric].notna().sum()) for t in tool_ids]
            ax.set_xticks(np.arange(1, len(tool_ids) + 1), [f"n={n}" for n in counts], fontsize=10)
            if not any(counts):
                ax.text(.5, .5, "No available values", transform=ax.transAxes,
                        ha="center", va="center", color="#6B7280", fontsize=13)
        win_ax = axes[len(metrics)]
        win_ax.set_title("Experiments ranked first", fontsize=17, fontweight="bold", pad=10)
        draw_ranked_first(win_ax, sub, tool_ids, colors, metrics[:2] if stem_suffix == "ranking" else metrics)
        for ax in axes[len(metrics)+1:]:
            ax.axis("off")
        fig.legend([plt.Rectangle((0,0), 1, 1, color=colors[t], alpha=.72) for t in tool_ids],
                   list(labels.values()), loc="lower center", ncol=min(5, len(tool_ids)),
                   frameon=False, fontsize=13)
        fig.tight_layout(rect=(0.015,.075,.985,.94), h_pad=2.5, w_pad=2.0)
        save(fig, out, f"{pair_set}_{stem_suffix}")


def write_pair_set_results(per, tools, out: pathlib.Path, *, bootstrap, seed, group_bootstrap):
    out.mkdir(parents=True, exist_ok=True)
    ids = list(drawn_tools(tools))
    per.to_csv(out / "per_comparison.tsv", sep="\t", index=False)
    summarize(per, ids, bootstrap=bootstrap, seed=seed, group_bootstrap=group_bootstrap).to_csv(
        out / "summary.tsv", sep="\t", index=False)
    winner_table(per, ids).to_csv(out / "ranked_first.tsv", sep="\t", index=False)
    plot_ranking(per, tools, out / "plots", metrics=PRIMARY_METRICS, stem_suffix="ranking")
    plot_ranking(per, tools, out / "plots",
                 metrics=(*PRIMARY_METRICS[:2], *ORIGINAL_METRICS), stem_suffix="original_metrics")


def load_saved_metrics(run: pathlib.Path, *, min_per_state: int, top_n: int) -> pd.DataFrame:
    """Recover comparable original-style plots from a completed detailed run.

    The saved detailed metrics contain AP, AUROC, and rho. The per-gene score
    exports permit the top-N median for every pair set. Restricted decoy scores
    and expression tenths cannot be reconstructed from these exports; they
    remain missing instead of copying the FPS value.
    """
    from funmirbench.subreport_metrics import UNIVERSE_LABELS

    fps = pd.read_csv(run / "per_comparison.tsv", sep="\t")
    files = sorted((run / "reports" / "experiments").glob("*/metrics.tsv"))
    if not files:
        raise FileNotFoundError("No experiment metrics.tsv files found. Use a completed detailed run, "
                                "or run the benchmark with --pair-set-plots.")
    reverse_labels = {label: key for key, label in UNIVERSE_LABELS.items()}
    parts = []
    for path in files:
        frame = pd.read_csv(path, sep="\t")
        frame["pair_set"] = frame["pair_set"].replace(reverse_labels)
        if not frame.pair_set.isin(UNIVERSES).all():
            raise ValueError(f"Unknown pair set in {path}")
        frame = frame.rename(columns={"auroc": "auroc_d05", "spearman": "spearman_shrunk",
                                      "average_precision": "average_precision_d05",
                                      "n_responsive": "n_responsive_d05",
                                      "n_no_response": "n_no_response_d05",
                                      "prevalence": "responsive_prevalence",
                                      "classification_note": "auroc_na_reason_d05"})
        frame["top_effect_budget"] = top_n
        frame["top_effect_median_shrunk"] = np.nan
        frame["top_effect_eligible_weight"] = np.nan
        frame["coverage"] = frame.n_scored / frame.n_genes.replace(0, np.nan)
        full_size = frame.loc[frame.pair_set == "fps", "n_genes"].iloc[0]
        frame["pair_fraction"] = frame.n_genes / full_size
        gene_path = path.parent / "plots" / "data" / "gene_scores_and_enrichment.tsv.gz"
        if gene_path.is_file():
            g = pd.read_csv(gene_path, sep="\t").set_index("gene_id")
            table = g.rename(columns={"effect": "oriented_logFC_shrunk", "state": "state_d05"})
            ids = frame.predictor.unique()
            raw = table[[f"score:{tool}" for tool in ids]].rename(columns={f"score:{tool}": tool for tool in ids})
            for index, row in frame.iterrows():
                selected = masks(raw, row.predictor, row.pair_set)
                if int(selected.sum()) != row.n_genes:
                    raise ValueError(f"Pair-set size mismatch between detailed metrics and gene scores: {path}")
                extra = response_and_top_metrics(table.loc[selected], table[f"ranked_score:{row.predictor}"],
                                                 min_per_state=min_per_state, top_n=top_n)
                for col in ("top_effect_median_shrunk", "top_effect_eligible_weight"):
                    frame.loc[index, col] = extra[col]
        parts.append(frame)
    per = pd.concat(parts, ignore_index=True)
    keys = ["experiment_id", "predictor", "pair_set"]
    actual = per.set_index(keys).index
    expected = fps[["experiment_id", "predictor"]].merge(pd.DataFrame({"pair_set": UNIVERSES}), how="cross")
    expected = expected.set_index(keys).index
    if not actual.is_unique or set(actual) != set(expected):
        raise ValueError("Detailed metrics do not cover the same comparisons and predictors as per_comparison.tsv, "
                         "with exactly one record for each of the three pair sets.")
    extra_cols = ["spearman_within_tenths_shrunk", "auroc_within_tenths_d05",
                  "spearman_above_decoys_shrunk"]
    legacy = fps.assign(pair_set="fps")
    joined = per.merge(legacy[keys + ["auroc_d05", "spearman_shrunk"] + extra_cols],
                       on=keys, how="left", suffixes=("", "_legacy"), validate="one_to_one")
    is_fps = joined.pair_set == "fps"
    for metric in ("auroc_d05", "spearman_shrunk"):
        if not np.allclose(joined.loc[is_fps, metric], joined.loc[is_fps, f"{metric}_legacy"],
                           equal_nan=True, rtol=1e-8, atol=1e-10):
            raise ValueError(f"Saved FPS {metric} values disagree with the aggregate report.")
        joined = joined.drop(columns=f"{metric}_legacy")
    return joined


def main():
    """Regenerate plots without loading the benchmark/prediction datasets."""
    import argparse
    import yaml
    from funmirbench.benchmark import group_bootstrap

    parser = argparse.ArgumentParser(description=main.__doc__)
    parser.add_argument("--run-dir", type=pathlib.Path, required=True)
    parser.add_argument("--predictors-tsv", type=pathlib.Path,
                        default=pathlib.Path("metadata/predictions_info.tsv"))
    parser.add_argument("--output-dir", type=pathlib.Path)
    args = parser.parse_args()
    run = args.run_dir.resolve()
    config_path = run / "benchmark_config.yaml"
    if not config_path.is_file():
        raise FileNotFoundError(f"Missing run configuration: {config_path}")
    config = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    ev, rep = config.get("evaluation") or {}, config.get("reports") or {}
    per = load_saved_metrics(run, min_per_state=int(ev.get("min_per_state", 30)),
                             top_n=int(rep.get("top_n", 100)))
    registry = pd.read_csv(args.predictors_tsv, sep="\t")
    ids = list(per.predictor.unique())
    order = registry[registry.tool_id.isin(ids)].copy()
    unknown = [tool for tool in ids if tool not in set(order.tool_id)]
    if unknown:
        order = pd.concat([order, pd.DataFrame({"tool_id": unknown, "official_name": unknown})], ignore_index=True)
    out = args.output_dir or run / "pair_set_results_from_reports"
    write_pair_set_results(per, order, out, bootstrap=int(ev.get("bootstrap", 2000)),
                           seed=int(ev.get("seed", 0)), group_bootstrap=group_bootstrap)
    print(f"Wrote {out}. Restricted decoy and expression-stratified metrics require a fresh --pair-set-plots run.")


if __name__ == "__main__":
    main()
