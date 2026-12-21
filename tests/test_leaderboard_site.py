import copy
import importlib.util
import json
import pathlib
import tempfile
import unittest

import pandas as pd
import yaml

from funmirbench import plots

ROOT = pathlib.Path(__file__).resolve().parent.parent
SCRIPT_PATH = ROOT / "leaderboard/scripts/process_submission.py"
SPEC = importlib.util.spec_from_file_location("process_submission", SCRIPT_PATH)
ps = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(ps)


def _make_fake_community_payload(baseline: dict, tool_id: str = "demo_net", boost: float = 0.05) -> dict:
    """Create a valid 6-predictor leaderboard.json (5 baselines + 1 new community predictor)."""
    payload = copy.deepcopy(baseline)
    base_entry = copy.deepcopy(baseline["main"]["leaderboard"][0])
    base_entry["predictor"] = tool_id
    base_entry["name"] = "DemoNet v1"

    for row in base_entry["per_experiment"]:
        if row["auroc_d05"] is not None:
            row["auroc_d05"] = min(0.99, row["auroc_d05"] + boost)
        if row["spearman_shrunk"] is not None:
            row["spearman_shrunk"] = min(0.99, row["spearman_shrunk"] + boost)
        if row["spearman_above_decoys_shrunk"] is not None:
            row["spearman_above_decoys_shrunk"] = min(1.5, row["spearman_above_decoys_shrunk"] + boost)
        if row["precision_at_50_recall"] is not None:
            row["precision_at_50_recall"] = min(0.99, row["precision_at_50_recall"] + boost)
            row["precision_over_random"] = row["precision_over_random"] + 1.0

    for metric in ("auroc_d05", "spearman_shrunk", "spearman_above_decoys_shrunk"):
        vals = [r[metric] for r in base_entry["per_experiment"] if r[metric] is not None]
        mean = sum(vals) / len(vals)
        base_entry["performance"]["all"][metric]["mean"] = mean
        base_entry["performance"]["all"][metric]["ci95_low"] = max(-1.0, mean - 0.03)
        base_entry["performance"]["all"][metric]["ci95_high"] = min(1.0, mean + 0.03)
        base_entry["performance"]["all"][metric]["n_comparisons"] = len(vals)

    payload["main"]["leaderboard"].append(base_entry)
    payload["metadata"]["predictor_count"] = len(payload["main"]["leaderboard"])
    return payload


class LeaderboardSiteTests(unittest.TestCase):
    def setUp(self):
        self.baseline_path = ROOT / "leaderboard/baseline.json"
        self.baseline = json.loads(self.baseline_path.read_text(encoding="utf-8"))

    def test_baseline_wins_match_plots_module(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = pathlib.Path(tmp) / "site.json"
            site = ps.build_site_data(
                baseline_path=self.baseline_path,
                submissions_dir=pathlib.Path(tmp) / "empty_subs",
                out_path=out,
            )
            per = pd.read_csv(ROOT / "benchmark_results/per_comparison.tsv", sep="\t")
            prec = pd.read_csv(ROOT / "benchmark_results/precision_at_recall.tsv", sep="\t")
            tools = pd.read_csv(ROOT / "metadata/predictions_info.tsv", sep="\t")
            tids = [p["predictor"] for p in site["predictors"]]
            tools = tools[tools.tool_id.isin(tids)]

            for metric in ("auroc_d05", "spearman_shrunk"):
                expected = plots.experiments_won(per, tids, metric).to_dict()
                actual = {p["predictor"]: p["wins"][metric] for p in site["predictors"]}
                self.assertEqual(actual, expected)

            expected_p50 = (
                plots.best_per_experiment(prec, plots.drawn_tools(tools))["predictor"]
                .value_counts()
                .reindex(tids, fill_value=0)
                .to_dict()
            )
            actual_p50 = {p["predictor"]: p["wins"]["precision_at_50_recall"] for p in site["predictors"]}
            self.assertEqual(actual_p50, expected_p50)

    def test_ingest_and_build_recalculates_wins_with_community_submission(self):
        payload = _make_fake_community_payload(self.baseline, tool_id="demo_net", boost=0.15)
        issue_body = (
            "### leaderboard.json\n\n"
            f"```json\n{json.dumps(payload)}\n```\n\n"
            "### Public GitHub repository URL\n\nhttps://github.com/example-lab/demo-net\n\n"
            "### Short description (optional)\n\nTest predictor.\n"
        )
        fields = ps.parse_issue_form(issue_body)
        parsed_payload = ps.load_submitted_payload(fields["leaderboard.json"])

        with tempfile.TemporaryDirectory() as tmp:
            subs = pathlib.Path(tmp) / "submissions"
            out_file = ps.ingest_submission(
                baseline_path=self.baseline_path,
                submissions_dir=subs,
                payload=parsed_payload,
                requested_tool_id=None,
                display_name=None,
                repo_url=fields["Public GitHub repository URL"],
                paper_url="",
                description=fields["Short description (optional)"],
                submitted_by="alice",
                issue_number=999,
                skip_network_check=True,
            )
            self.assertEqual(out_file.name, "demo_net.json")
            saved = json.loads(out_file.read_text(encoding="utf-8"))
            self.assertEqual(saved["name"], "DemoNet v1")

            # Same author can update; a different author cannot overwrite demo_net.
            ps.ingest_submission(
                baseline_path=self.baseline_path,
                submissions_dir=subs,
                payload=parsed_payload,
                requested_tool_id="demo_net",
                display_name="DemoNet v1.1",
                repo_url="https://github.com/example-lab/demo-net",
                paper_url="",
                description="Updated.",
                submitted_by="alice",
                issue_number=1000,
                skip_network_check=True,
            )
            with self.assertRaisesRegex(ps.SubmissionError, "already submitted by @alice"):
                ps.ingest_submission(
                    baseline_path=self.baseline_path,
                    submissions_dir=subs,
                    payload=parsed_payload,
                    requested_tool_id="demo_net",
                    display_name="Hijack",
                    repo_url="https://github.com/bob/hijack",
                    paper_url="",
                    description="",
                    submitted_by="bob",
                    issue_number=1001,
                    skip_network_check=True,
                )

            site = ps.build_site_data(
                baseline_path=self.baseline_path,
                submissions_dir=subs,
                out_path=pathlib.Path(tmp) / "leaderboard_site.json",
            )
            self.assertEqual(site["metadata"]["predictor_count"], 6)
            self.assertEqual(site["metadata"]["community_count"], 1)
            by_id = {p["predictor"]: p for p in site["predictors"]}
            self.assertEqual(by_id["demo_net"]["name"], "DemoNet v1.1")
            self.assertGreater(by_id["demo_net"]["wins"]["auroc_d05"], 0)
            self.assertEqual(sum(p["wins"]["auroc_d05"] for p in site["predictors"]), 58)
            self.assertEqual(sum(p["wins"]["spearman_shrunk"] for p in site["predictors"]), 72)

    def test_validation_rejects_baseline_overwrite_tampered_mean_and_bad_urls(self):
        payload = _make_fake_community_payload(self.baseline, tool_id="demo_net")
        with tempfile.TemporaryDirectory() as tmp:
            subs = pathlib.Path(tmp) / "submissions"
            # Baseline overwrite blocked
            with self.assertRaisesRegex(ps.SubmissionError, "official baseline"):
                ps.ingest_submission(
                    baseline_path=self.baseline_path,
                    submissions_dir=subs,
                    payload=payload,
                    requested_tool_id="mirbind2",
                    display_name="Fake",
                    repo_url="https://github.com/example/repo",
                    paper_url="",
                    description="",
                    submitted_by="alice",
                    issue_number=1,
                    skip_network_check=True,
                )
            # Non-GitHub repo blocked
            with self.assertRaisesRegex(ps.SubmissionError, "public GitHub repository URL"):
                ps.ingest_submission(
                    baseline_path=self.baseline_path,
                    submissions_dir=subs,
                    payload=payload,
                    requested_tool_id="demo_net",
                    display_name="Demo",
                    repo_url="https://example.com/repo",
                    paper_url="",
                    description="",
                    submitted_by="alice",
                    issue_number=2,
                    skip_network_check=True,
                )
            # Tampered mean vs per_experiment blocked
            bad_mean = copy.deepcopy(payload)
            bad_mean["main"]["leaderboard"][-1]["performance"]["all"]["auroc_d05"]["mean"] = 0.95
            bad_mean["main"]["leaderboard"][-1]["performance"]["all"]["auroc_d05"]["ci95_low"] = 0.90
            bad_mean["main"]["leaderboard"][-1]["performance"]["all"]["auroc_d05"]["ci95_high"] = 0.99
            with self.assertRaisesRegex(ps.SubmissionError, "does not match mean of per_experiment"):
                ps.ingest_submission(
                    baseline_path=self.baseline_path,
                    submissions_dir=subs,
                    payload=bad_mean,
                    requested_tool_id="demo_net",
                    display_name="Demo",
                    repo_url="https://github.com/example/repo",
                    paper_url="",
                    description="",
                    submitted_by="alice",
                    issue_number=3,
                    skip_network_check=True,
                )
            # Missing experiment blocked
            bad_exp = copy.deepcopy(payload)
            bad_exp["main"]["leaderboard"][-1]["per_experiment"].pop()
            with self.assertRaisesRegex(ps.SubmissionError, "experiment_id set does not match"):
                ps.ingest_submission(
                    baseline_path=self.baseline_path,
                    submissions_dir=subs,
                    payload=bad_exp,
                    requested_tool_id="demo_net",
                    display_name="Demo",
                    repo_url="https://github.com/example/repo",
                    paper_url="",
                    description="",
                    submitted_by="alice",
                    issue_number=4,
                    skip_network_check=True,
                )
            # Multiline / control characters in predictor display name blocked
            for bad_name in ("Demo\nNet", "Demo\r\nNet", "DemoNet\n", "Demo\tNet"):
                bad_payload = copy.deepcopy(payload)
                bad_payload["main"]["leaderboard"][-1]["name"] = bad_name
                with self.assertRaisesRegex(ps.SubmissionError, "newlines or control characters"):
                    ps.ingest_submission(
                        baseline_path=self.baseline_path,
                        submissions_dir=subs,
                        payload=bad_payload,
                        requested_tool_id="demo_net",
                        display_name=None,
                        repo_url="https://github.com/example/repo",
                        paper_url="",
                        description="",
                        submitted_by="alice",
                        issue_number=5,
                        skip_network_check=True,
                    )
                with self.assertRaisesRegex(ps.SubmissionError, "newlines or control characters"):
                    ps.ingest_submission(
                        baseline_path=self.baseline_path,
                        submissions_dir=subs,
                        payload=payload,
                        requested_tool_id="demo_net",
                        display_name=bad_name,
                        repo_url="https://github.com/example/repo",
                        paper_url="",
                        description="",
                        submitted_by="alice",
                        issue_number=6,
                        skip_network_check=True,
                    )
        # Disallowed JSON download host blocked
        with self.assertRaisesRegex(ps.SubmissionError, "not allowed"):
            ps.load_submitted_payload("https://evil.example.com/leaderboard.json")

    def test_github_workflow_and_issue_template_yaml_valid(self):
        for rel in (
            ".github/ISSUE_TEMPLATE/submit_predictor.yml",
            ".github/workflows/process-submission.yml",
            ".github/workflows/deploy-pages.yml",
        ):
            parsed = yaml.safe_load((ROOT / rel).read_text(encoding="utf-8"))
            self.assertIsInstance(parsed, dict)


if __name__ == "__main__":
    unittest.main()
