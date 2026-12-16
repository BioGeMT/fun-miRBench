"""Machine-readable benchmark leaderboard output."""
from __future__ import annotations

import json
import pathlib

import pandas as pd

from funmirbench.plots import drawn_tools

MAIN_METRICS = ("auroc_d05", "spearman_shrunk", "spearman_above_decoys_shrunk")
SUMMARY_FIELDS = ("mean", "ci95_low", "ci95_high", "n_comparisons", "n_groups")


def _records(frame: pd.DataFrame | None) -> list[dict]:
    if frame is None:
        return []
    return json.loads(frame.to_json(orient="records", double_precision=15))


def _performance(summary: pd.DataFrame, predictor: str, subset: str) -> dict:
    rows = summary[(summary.predictor == predictor) & (summary.subset == subset)]
    return {
        row["metric"]: {field: row[field] for field in SUMMARY_FIELDS}
        for row in _records(rows[rows.metric.isin(MAIN_METRICS)])
    }


def _fraction(numerator: int, denominator: int) -> float | None:
    return numerator / denominator if denominator else None


def _leaderboard_rows(summary: pd.DataFrame, per_comparison: pd.DataFrame, coverage: pd.DataFrame,
                      recovery: pd.DataFrame, precision_at_recall: pd.DataFrame,
                      tools: pd.DataFrame, budgets: tuple[int, ...]) -> list[dict]:
    labels = drawn_tools(tools)
    tool_ids = list(labels)
    coverage_by_predictor = coverage.set_index("predictor")
    experiment_columns = [
        "experiment_id", "predictor", "auroc_d05", "spearman_shrunk", "spearman_above_decoys_shrunk",
    ]
    precision_columns = [
        "experiment_id", "predictor", "precision", "precision_over_random", "false_positives_per_true_positive",
    ]
    experiment_metrics = per_comparison[experiment_columns].merge(
        precision_at_recall[precision_columns], on=["experiment_id", "predictor"], how="left",
    ).rename(columns={"precision": "precision_at_50_recall"})
    per_experiment_columns = [
        "experiment_id", "auroc_d05", "spearman_shrunk", "spearman_above_decoys_shrunk",
        "precision_at_50_recall", "precision_over_random", "false_positives_per_true_positive",
    ]

    rows = []
    for predictor in tool_ids:
        coverage_row = coverage_by_predictor.loc[predictor]
        predictor_experiments = experiment_metrics[experiment_metrics.predictor == predictor]
        predictor_recovery = recovery[recovery.predictor == predictor]
        rows.append({
            "predictor": predictor,
            "name": labels[predictor],
            "performance": {
                subset: _performance(summary, predictor, subset)
                for subset in ("all", "unflagged")
            },
            "coverage": {
                "gene_coverage": {
                    "scored": int(coverage_row.genes_covered),
                    "total": int(coverage_row.genes_measured),
                    "fraction": _fraction(int(coverage_row.genes_covered), int(coverage_row.genes_measured)),
                },
                "experiments_retained": int(coverage_row.experiments_retained),
                "experiments_total": int(coverage_row.experiments_total),
                "responsive_pair_coverage": {
                    "scored": int(coverage_row.responsive_scored),
                    "total": int(coverage_row.responsive_total),
                    "fraction": _fraction(int(coverage_row.responsive_scored), int(coverage_row.responsive_total)),
                },
                "no_response_pair_coverage": {
                    "scored": int(coverage_row.no_response_scored),
                    "total": int(coverage_row.no_response_total),
                    "fraction": _fraction(int(coverage_row.no_response_scored), int(coverage_row.no_response_total)),
                },
            },
            "recovery": [
                {
                    "budget": budget,
                    "mean_recall": (
                        float(predictor_recovery.loc[predictor_recovery.budget == budget, "recall"].mean())
                        if (predictor_recovery.budget == budget).any() else None
                    ),
                }
                for budget in budgets
            ],
            "per_experiment": _records(predictor_experiments[per_experiment_columns]),
        })
    return rows


def write_leaderboard(path: pathlib.Path, *, metadata: dict, summary: pd.DataFrame,
                      per_comparison: pd.DataFrame, coverage: pd.DataFrame,
                      recovery: pd.DataFrame, precision_at_recall: pd.DataFrame,
                      tools: pd.DataFrame, budgets: tuple[int, ...]) -> None:

    payload = {
        "schema_version": 1,
        "metadata": metadata,
        "main": {
            "leaderboard": _leaderboard_rows(summary, per_comparison, coverage, recovery,
                                               precision_at_recall, tools, budgets),
        },
    }
    path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
