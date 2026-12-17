import pathlib
import tempfile
import unittest

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

from funmirbench import benchmark
from funmirbench.publication_pair_sets import (
    collect_pair_set_metrics, load_saved_metrics, matched_experiments,
    response_and_top_metrics, winners, write_pair_set_results,
)
from funmirbench.subreport_metrics import UNIVERSES, UNIVERSE_LABELS, metrics


class PairSetPublicationTests(unittest.TestCase):
    def setUp(self):
        self.table = pd.DataFrame({
            "eligible": [True] * 8,
            "state_d05": ["responsive", "responsive", "no_response_above_margin",
                          "no_response_above_margin", "unresolved", "responsive",
                          "no_response_above_margin", "no_response_above_margin"],
            "oriented_logFC_shrunk": [2, 1, -.2, -.8, .3, 1.2, -.4, -.6],
            "expression_tenth": [1] * 8,
        }, index=list("abcdefgh"))
        self.raw = pd.DataFrame({"a": [4, 3, 1, 0, np.nan, np.nan, np.nan, np.nan],
                                 "b": [4, np.nan, 1, np.nan, 3, 2, np.nan, 0]},
                                index=self.table.index)
        self.ranks = {tool: benchmark.rank_last(self.raw[tool], self.table.index) for tool in self.raw}
        self.decoys = {tool: [benchmark.rank_last(pd.Series(np.arange(8), index=self.table.index),
                                                    self.table.index)] for tool in self.raw}

    def collect(self, min_per_state=1):
        fps = {tool: {"experiment_id": "E1", "dependency_group": "g1", "action": "keep",
                      "predictor": tool, **benchmark.score_metrics(ranking, self.table,
                                                                   min_per_state=min_per_state)}
               for tool, ranking in self.ranks.items()}
        effects = self.table.oriented_logFC_shrunk.to_numpy(float)
        above = {tool: benchmark.spearman_above_decoys(ranking.to_numpy(float),
                 [d.to_numpy(float) for d in self.decoys[tool]], effects)
                 for tool, ranking in self.ranks.items()}
        return pd.DataFrame(collect_pair_set_metrics(
            self.table, self.raw, self.ranks, self.decoys, fps, above,
            min_per_state=min_per_state, top_n=3, score_metrics=benchmark.score_metrics,
            spearman_above_decoys=benchmark.spearman_above_decoys))

    def test_pair_set_membership_metrics_and_decoys(self):
        per = self.collect().set_index(["pair_set", "predictor"])
        self.assertEqual(len(per), 6)
        self.assertEqual(per.loc[("fps", "a"), "n_genes"], 8)
        self.assertEqual(per.loc[("ips", "a"), "n_genes"], 2)
        self.assertEqual(per.loc[("ips", "b"), "n_genes"], 2)
        self.assertEqual(per.loc[("own_scored", "a"), "n_genes"], 4)
        self.assertEqual(per.loc[("own_scored", "b"), "n_genes"], 5)
        self.assertEqual(per.loc[("ips", "a"), "auroc_d05"], 1)
        self.assertTrue(np.isnan(per.loc[("ips", "a"), "spearman_shrunk"]))
        self.assertTrue(np.isnan(per.loc[("ips", "a"), "top_effect_median_shrunk"]))
        for pair_set in UNIVERSES:
            for tool in self.raw:
                detail, _ = metrics(self.table, self.raw, self.ranks[tool], tool, pair_set, 1)
                row = per.loc[(pair_set, tool)]
                for detailed, public in [("auroc", "auroc_d05"), ("spearman", "spearman_shrunk"),
                                         ("average_precision", "average_precision_d05")]:
                    np.testing.assert_allclose(detail[detailed], row[public], equal_nan=True)
        mask = self.raw.a.notna().to_numpy()
        effect = self.table.oriented_logFC_shrunk.to_numpy(float)[mask]
        expected = benchmark.spearman_above_decoys(self.ranks["a"].to_numpy(float)[mask],
                   [d.to_numpy(float)[mask] for d in self.decoys["a"]], effect)
        self.assertAlmostEqual(per.loc[("own_scored", "a"), "spearman_above_decoys_shrunk"], expected)

    def test_minimum_labelled_counts_and_tied_top_budget(self):
        per = self.collect(min_per_state=2).set_index(["pair_set", "predictor"])
        self.assertTrue(np.isnan(per.loc[("ips", "a"), "auroc_d05"]))
        self.assertTrue(np.isnan(per.loc[("ips", "a"), "average_precision_d05"]))
        ranking = pd.Series([5, 5, 5, 0, 0, 0, 0, 0], index=self.table.index)
        result = response_and_top_metrics(self.table, ranking, min_per_state=1, top_n=2)
        self.assertAlmostEqual(result["top_effect_eligible_weight"], 2.0)
        self.assertEqual(result["top_effect_median_shrunk"], 1)
        labelled = self.table.state_d05 != "unresolved"
        self.assertAlmostEqual(result["average_precision_d05"],
                               average_precision_score(self.table.state_d05[labelled] == "responsive",
                                                       ranking[labelled]))

    def test_matched_comparisons_and_wins(self):
        per = self.collect()
        self.assertEqual(matched_experiments(per, "auroc_d05", ["a", "b"]), ["E1"])
        self.assertEqual(matched_experiments(per, "spearman_shrunk", ["a", "b"]), [])
        counts, n = winners(per[per.pair_set == "ips"], ["a", "b"], "auroc_d05")
        self.assertEqual(n, 1)
        self.assertEqual(counts.to_dict(), {"a": .5, "b": .5})
        counts, n = winners(per[per.pair_set == "ips"], ["a", "b"], "spearman_shrunk")
        self.assertEqual(n, 0)
        self.assertEqual(counts.sum(), 0)

    def test_exports_and_saved_metrics(self):
        per = self.collect()
        with tempfile.TemporaryDirectory() as temp:
            run = pathlib.Path(temp)
            fps = per[per.pair_set == "fps"].copy()
            fps.to_csv(run / "per_comparison.tsv", sep="\t", index=False)
            folder = run / "reports" / "experiments" / "E1"
            (folder / "plots" / "data").mkdir(parents=True)
            rows = []
            for pair_set in UNIVERSES:
                for tool in self.raw:
                    record, _ = metrics(self.table, self.raw, self.ranks[tool], tool, pair_set, 1)
                    record.update(experiment_id="E1", dependency_group="g1", action="keep",
                                  pair_set=UNIVERSE_LABELS[pair_set])
                    rows.append(record)
            pd.DataFrame(rows).drop(columns="universe").to_csv(folder / "metrics.tsv", sep="\t", index=False)
            genes = self.table.rename(columns={"oriented_logFC_shrunk": "effect", "state_d05": "state"}).copy()
            for tool in self.raw:
                genes[f"score:{tool}"] = self.raw[tool]
                genes[f"ranked_score:{tool}"] = self.ranks[tool]
            genes.rename_axis("gene_id").reset_index().to_csv(
                folder / "plots/data/gene_scores_and_enrichment.tsv.gz", sep="\t", index=False)
            restored = load_saved_metrics(run, min_per_state=1, top_n=3)
            key = ["experiment_id", "predictor", "pair_set"]
            for metric in ("auroc_d05", "spearman_shrunk", "average_precision_d05", "top_effect_median_shrunk"):
                np.testing.assert_allclose(restored.set_index(key)[metric].sort_index(),
                                           per.set_index(key)[metric].sort_index(), equal_nan=True)
            self.assertTrue(restored.loc[restored.pair_set != "fps", "spearman_above_decoys_shrunk"].isna().all())
            tools = pd.DataFrame({"tool_id": ["a", "b"], "official_name": ["Tool A", "Tool B"]})
            out = run / "pair_set_results"
            write_pair_set_results(per, tools, out, bootstrap=5, seed=0, group_bootstrap=benchmark.group_bootstrap)
            self.assertEqual(len(list((out/"plots").glob("*.png"))), 6)
            self.assertTrue((out / "summary.tsv").is_file())
            self.assertTrue((out / "ranked_first.tsv").is_file())
            # Detect a partial/stale run instead of silently publishing fewer experiments.
            file = folder / "metrics.tsv"
            pd.read_csv(file, sep="\t").iloc[:-1].to_csv(file, sep="\t", index=False)
            with self.assertRaisesRegex(ValueError, "do not cover"):
                load_saved_metrics(run, min_per_state=1, top_n=3)
