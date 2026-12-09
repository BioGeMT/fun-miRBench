"""Optional plots comparing predictor coverage with gene 3'UTR properties."""

from __future__ import annotations

import logging
import pathlib

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator
from matplotlib.ticker import LogFormatter, LogLocator
from scipy.ndimage import gaussian_filter1d

from funmirbench.gene_ids import strip_ensembl_version

logger = logging.getLogger(__name__)


def gene_property_membership(comps: pd.DataFrame, tables: dict, preds: dict) -> pd.DataFrame:
    """Classify eligible experiment-gene pairs by IPS membership.

    IPS pairs have a score from every predictor selected for the run. The
    non-IPS group contains eligible pairs missing one or more selected scores.
    """
    if not preds:
        raise ValueError("Gene-property plots require at least one selected predictor")

    rows = []
    for comparison in comps.itertuples(index=False):
        table = tables[comparison.experiment_id]
        eligible = table.eligible.to_numpy(bool)
        genes = pd.Index(table.index.map(strip_ensembl_version), name="gene_id")
        fgs_genes = genes[eligible]
        if not len(fgs_genes):
            continue

        scored_by_all = np.ones(len(fgs_genes), dtype=bool)
        for by_mirna in preds.values():
            scores = by_mirna.get(comparison.mirna_name)
            if scores is None:
                scored_by_all[:] = False
            else:
                scored_by_all &= fgs_genes.isin(scores.index)

        rows.extend(
            {
                "experiment_id": comparison.experiment_id,
                "gene_id": gene_id,
                "gene_set": "IPS pairs" if is_ips else "non-IPS pairs",
            }
            for gene_id, is_ips in zip(fgs_genes, scored_by_all)
        )

    if not rows:
        raise ValueError("No eligible experiment-gene pairs are available for gene-property plots")
    return pd.DataFrame(rows).drop_duplicates(["experiment_id", "gene_id"])


def gene_property_qc_table(table: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for gene_set, group in table.groupby("gene_set", sort=False):
        length = pd.to_numeric(group["utr3_length_bp"], errors="coerce")
        phastcons = pd.to_numeric(group["mean_phastCons"], errors="coerce")
        rows.append(
            {
                "gene_set": gene_set,
                "n_experiment_gene_pairs": int(len(group)),
                "n_unique_genes": int(group["gene_id"].nunique()),
                "n_with_utr3_length": int(length.notna().sum()),
                "utr3_length_match_fraction": float(length.notna().mean()),
                "median_utr3_length_bp": float(length.median()),
                "n_with_phastCons": int(phastcons.notna().sum()),
                "phastCons_match_fraction": float(phastcons.notna().mean()),
                "median_mean_phastCons": float(phastcons.median()),
            }
        )
    return pd.DataFrame(rows)


def _plot_gene_property_distribution(
    table: pd.DataFrame,
    *,
    value_col: str,
    xlabel: str,
    png_path: pathlib.Path,
) -> None:
    data = table.copy()
    data[value_col] = pd.to_numeric(data[value_col], errors="coerce")
    data = data.dropna(subset=[value_col])
    if data.empty:
        raise ValueError(f"No annotated values available for {png_path.name}")

    ips = data.loc[data.gene_set == "IPS pairs", value_col].to_numpy(float)
    non_ips = data.loc[data.gene_set == "non-IPS pairs", value_col].to_numpy(float)
    log_axis = value_col == "utr3_length_bp"
    if log_axis:
        ips = ips[ips > 0]
        non_ips = non_ips[non_ips > 0]
    if not len(ips) and not len(non_ips):
        raise ValueError(f"No usable values available for {png_path.name}")

    all_values = np.concatenate([values for values in (ips, non_ips) if len(values)])
    lower, upper = (float(np.quantile(all_values, q)) for q in (0.01, 0.99))
    if log_axis:
        lower, upper = np.log10(max(lower, np.finfo(float).tiny)), np.log10(upper)
        ips, non_ips = np.log10(ips), np.log10(non_ips)
    if upper <= lower:
        lower, upper = float(np.min(all_values)), float(np.max(all_values))
        if log_axis:
            lower, upper = np.log10(max(lower, np.finfo(float).tiny)), np.log10(upper)
    if upper <= lower:
        lower, upper = lower - 0.5, upper + 0.5

    edges = np.linspace(lower, upper, 501)
    centers = (edges[:-1] + edges[1:]) / 2
    colors = {"IPS pairs": "#2878A5", "non-IPS pairs": "#D65F59"}
    counts = {"IPS pairs": ips, "non-IPS pairs": non_ips}
    fig, ax = plt.subplots(figsize=(8.0, 3.8))
    fig.subplots_adjust(left=0.10, right=0.98, top=0.83, bottom=0.20)
    plot_x = np.power(10.0, centers) if log_axis else centers
    densities = {}
    for group_name, values in counts.items():
        if not len(values):
            continue
        density, _ = np.histogram(values, bins=edges, density=True)
        densities[group_name] = gaussian_filter1d(density, sigma=2.2, mode="nearest")
    common_peak = max(float(density.max()) for density in densities.values())
    for group_name, values in counts.items():
        if not len(values):
            continue
        density = densities[group_name] / max(common_peak, 1e-12)
        direction = 1.0 if group_name == "IPS pairs" else -1.0
        ax.fill_between(plot_x, 0, direction * density, color=colors[group_name], alpha=0.72)
        ax.plot(plot_x, direction * density, color=colors[group_name], linewidth=1.8,
                label=f"{group_name} (n={len(values):,})")
        peak_x = float(centers[int(np.argmax(density))])
        if log_axis:
            peak_x = 10.0**peak_x
        ax.vlines(peak_x, 0, direction * 0.28, color=colors[group_name], linewidth=1.0)

    ax.set_xlabel(xlabel, labelpad=8)
    ax.set_xlim(10**lower, 10**upper) if log_axis else ax.set_xlim(lower, upper)
    ax.set_ylim(-1.06, 1.06)
    ax.set_yticks([])
    ax.axhline(0, color="#485563", linewidth=0.85)
    ax.grid(axis="x", color="#D8DEE9", linewidth=0.65, alpha=0.65)
    ax.set_axisbelow(True)
    if log_axis:
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
        ax.xaxis.set_major_formatter(LogFormatter(base=10, labelOnlyBase=False))
    else:
        ax.xaxis.set_major_locator(MaxNLocator(nbins=7))
    ax.tick_params(axis="both", labelsize=9, length=4, width=0.8)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_color("#9AA5B1")
    ax.spines["bottom"].set_color("#9AA5B1")
    ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, 1.27), ncol=2)
    png_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_path, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(png_path.with_suffix(".svg"), format="svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def write_gene_property_outputs(membership: pd.DataFrame, annotations: pd.DataFrame, out_dir: pathlib.Path) -> None:
    """Write source/QC tables and the UTR-length and phastCons conservation figures."""
    required = {"gene_id", "utr3_length_bp", "mean_phastCons"}
    missing = sorted(required - set(annotations.columns))
    if missing:
        raise ValueError(f"Gene-property annotations are missing required columns: {missing}")
    annotation_columns = [column for column in ("gene_id", "utr3_length_bp", "mean_phastCons") if column in annotations]
    table = membership.merge(annotations[annotation_columns], on="gene_id", how="left", validate="many_to_one")
    tables_dir = out_dir / "tables"
    plots_dir = out_dir / "plots"
    tables_dir.mkdir(parents=True, exist_ok=True)
    table.to_csv(tables_dir / "gene_property_values.tsv.gz", sep="\t", index=False)
    gene_property_qc_table(table).to_csv(tables_dir / "gene_property_qc.tsv", sep="\t", index=False)
    _plot_gene_property_distribution(
        table,
        value_col="utr3_length_bp",
        xlabel="3'UTR Length (bp)",
        png_path=plots_dir / "utr3_length_by_predictor_coverage.png",
    )
    _plot_gene_property_distribution(
        table,
        value_col="mean_phastCons",
        xlabel="Mean 3'UTR conservation score (phastCons)",
        png_path=plots_dir / "utr3_conservation_by_predictor_coverage.png",
    )
    logger.info("Wrote gene-property plots and tables to %s", out_dir)
