"""Validate community leaderboard submissions and build the static site dataset.

Uses only the Python standard library so GitHub Actions workflows run without installing dependencies.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import math
import pathlib
import re
import urllib.error
import urllib.parse
import urllib.request

TOOL_ID_RE = re.compile(r"^[a-z0-9][a-z0-9_-]{1,48}$")
GITHUB_REPO_RE = re.compile(r"^https://github\.com/([A-Za-z0-9_.-]+)/([A-Za-z0-9_.-]+)/?$")
ALLOWED_JSON_HOSTS = {
    "github.com",
    "raw.githubusercontent.com",
    "objects.githubusercontent.com",
    "gist.githubusercontent.com",
}
MAX_JSON_BYTES = 2 * 1024 * 1024  # 2 MiB hard cap on downloaded submission files
MEAN_TOLERANCE = 1e-4

METRIC_BOUNDS = {
    "auroc_d05": (0.0, 1.0),
    "spearman_shrunk": (-1.0, 1.0),
    "spearman_above_decoys_shrunk": (-2.0, 2.0),
}
PER_EXP_BOUNDS = {
    "auroc_d05": (0.0, 1.0),
    "spearman_shrunk": (-1.0, 1.0),
    "spearman_above_decoys_shrunk": (-2.0, 2.0),
    "precision_at_50_recall": (0.0, 1.0),
    "precision_over_random": (0.0, 1e6),
    "false_positives_per_true_positive": (0.0, 1e9),
}


class SubmissionError(ValueError):
    """Raised when a community leaderboard submission fails validation."""


def _is_finite_number(value: object) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(float(value))


def _check_number(value: object, name: str, lo: float, hi: float, *, allow_none: bool = False) -> float | None:
    if value is None:
        if allow_none:
            return None
        raise SubmissionError(f"{name} must not be null.")
    if not _is_finite_number(value):
        raise SubmissionError(f"{name} must be a finite number.")
    num = float(value)
    if num < lo or num > hi:
        raise SubmissionError(f"{name}={num} is outside [{lo}, {hi}].")
    return num


def _check_nonneg_int(value: object, name: str) -> int:
    if not isinstance(value, int) or isinstance(value, bool) or value < 0:
        raise SubmissionError(f"{name} must be a non-negative integer.")
    return value


def parse_issue_form(body: str) -> dict[str, str]:
    """Parse a GitHub Issue Form markdown body (`### Heading\\n\\nValue`) into heading -> text."""
    sections: dict[str, list[str]] = {}
    current: str | None = None
    for line in body.splitlines():
        if line.startswith("### "):
            current = line[4:].strip()
            sections[current] = []
        elif current is not None:
            sections[current].append(line)
    parsed = {}
    for heading, lines in sections.items():
        text = "\n".join(lines).strip()
        if text == "_No response_":
            text = ""
        parsed[heading] = text
    return parsed


def _extract_json_source(raw_field: str) -> tuple[str, str]:
    """Return ('url', url) or ('inline', json_text) from the issue form leaderboard.json field."""
    text = raw_field.strip()
    if not text:
        raise SubmissionError("Missing leaderboard.json attachment, raw URL, or JSON content.")

    fenced = re.search(r"```(?:json)?\s*(\{.*\})\s*```", text, flags=re.DOTALL)
    if fenced:
        return "inline", fenced.group(1)
    if text.startswith("{") and text.endswith("}"):
        return "inline", text

    # GitHub Issue Form file attachments render as `[leaderboard.json](https://github.com/user-attachments/files/...)`
    md_link = re.search(r"\[[^\]]*\]\((https://[^\s)]+)\)", text)
    if md_link:
        return "url", md_link.group(1)
    plain_url = re.search(r"(https://[^\s]+)", text)
    if plain_url:
        return "url", plain_url.group(1)
    raise SubmissionError("Could not find a valid https:// URL or JSON object in the leaderboard.json field.")


def _fetch_json_url(url: str, github_token: str | None = None) -> dict:
    parsed = urllib.parse.urlparse(url)
    if parsed.scheme != "https" or parsed.hostname not in ALLOWED_JSON_HOSTS:
        raise SubmissionError(
            f"Submission JSON URL host {parsed.hostname!r} is not allowed; attach the file to the GitHub issue "
            "or link to a raw file on GitHub."
        )
    # Convert standard GitHub blob URLs to raw URLs automatically for convenience.
    if parsed.hostname == "github.com" and "/blob/" in parsed.path:
        parts = parsed.path.strip("/").split("/")
        if len(parts) >= 5 and parts[2] == "blob":
            owner, repo, _, ref = parts[:4]
            rest = "/".join(parts[4:])
            url = f"https://raw.githubusercontent.com/{owner}/{repo}/{ref}/{rest}"
    headers = {"User-Agent": "fun-miREval-leaderboard"}
    if github_token and parsed.hostname in {"github.com", "raw.githubusercontent.com"}:
        headers["Authorization"] = f"Bearer {github_token}"
    req = urllib.request.Request(url, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=20) as resp:
            raw = resp.read(MAX_JSON_BYTES + 1)
    except urllib.error.URLError as exc:
        raise SubmissionError(f"Failed to download leaderboard.json from {url}: {exc}") from exc
    if len(raw) > MAX_JSON_BYTES:
        raise SubmissionError(f"leaderboard.json exceeds maximum allowed size ({MAX_JSON_BYTES} bytes).")
    try:
        return json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise SubmissionError(f"Downloaded leaderboard.json is not valid UTF-8 JSON: {exc}") from exc


def load_submitted_payload(raw_field: str, *, github_token: str | None = None) -> dict:
    kind, value = _extract_json_source(raw_field)
    if kind == "inline":
        try:
            return json.loads(value)
        except json.JSONDecodeError as exc:
            raise SubmissionError(f"Pasted leaderboard.json is not valid JSON: {exc}") from exc
    return _fetch_json_url(value, github_token=github_token)


def normalize_github_repo_url(url: str) -> str:
    cleaned = url.strip().removesuffix(".git")
    match = GITHUB_REPO_RE.match(cleaned)
    if not match:
        raise SubmissionError(
            f"Repository URL {url!r} must be a public GitHub repository URL like https://github.com/owner/repo."
        )
    owner, repo = match.group(1), match.group(2)
    return f"https://github.com/{owner}/{repo}"


def verify_public_github_repo(repo_url: str, *, github_token: str | None = None) -> None:
    match = GITHUB_REPO_RE.match(repo_url)
    if not match:
        raise SubmissionError(f"Invalid GitHub repository URL: {repo_url!r}")
    owner, repo = match.group(1), match.group(2)
    api_url = f"https://api.github.com/repos/{owner}/{repo}"
    headers = {"Accept": "application/vnd.github+json", "User-Agent": "fun-miREval-leaderboard"}
    if github_token:
        headers["Authorization"] = f"Bearer {github_token}"
    req = urllib.request.Request(api_url, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=15) as resp:
            info = json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as exc:
        raise SubmissionError(
            f"GitHub repository {repo_url} could not be verified as public (HTTP {exc.code})."
        ) from exc
    except urllib.error.URLError as exc:
        raise SubmissionError(f"Could not reach GitHub API to verify {repo_url}: {exc}") from exc
    if info.get("private", True):
        raise SubmissionError(f"GitHub repository {repo_url} must be public.")


def load_baseline_reference(baseline_path: pathlib.Path) -> tuple[dict, set[str], list[str], list[int]]:
    baseline = json.loads(baseline_path.read_text(encoding="utf-8"))
    entries = baseline["main"]["leaderboard"]
    if not entries:
        raise SubmissionError("Baseline leaderboard has no predictors.")
    baseline_ids = {entry["predictor"] for entry in entries}
    expected_experiments = [row["experiment_id"] for row in entries[0]["per_experiment"]]
    expected_budgets = [int(row["budget"]) for row in entries[0]["recovery"]]
    return baseline, baseline_ids, expected_experiments, expected_budgets


def _validate_display_name(value: object) -> str:
    if not isinstance(value, str):
        raise SubmissionError("Predictor display name must be 1-80 characters.")
    if any(ord(ch) < 32 or ord(ch) == 127 or ch in "\u0085\u2028\u2029" for ch in value):
        raise SubmissionError("Predictor display name must not contain newlines or control characters.")
    cleaned = value.strip()
    if not (1 <= len(cleaned) <= 80):
        raise SubmissionError("Predictor display name must be 1-80 characters.")
    return cleaned


def validate_predictor_entry(entry: dict, *, expected_experiments: list[str], expected_budgets: list[int]) -> dict:
    """Validate one predictor entry from leaderboard.json and return a cleaned copy."""
    if not isinstance(entry, dict):
        raise SubmissionError("Predictor entry must be a JSON object.")

    predictor_id = entry.get("predictor")
    if not isinstance(predictor_id, str) or not TOOL_ID_RE.match(predictor_id):
        raise SubmissionError(
            f"Invalid predictor id {predictor_id!r}; use lowercase letters, digits, '-' or '_' (2-49 chars)."
        )
    name = _validate_display_name(entry.get("name"))

    # Validate per_experiment first so we can cross-check aggregate means against it.
    per_exp = entry.get("per_experiment")
    if not isinstance(per_exp, list):
        raise SubmissionError("per_experiment must be a list.")
    exp_ids = [row.get("experiment_id") for row in per_exp if isinstance(row, dict)]
    if len(exp_ids) != len(per_exp) or len(set(exp_ids)) != len(exp_ids):
        raise SubmissionError("per_experiment contains malformed or duplicate experiment_id entries.")
    if set(exp_ids) != set(expected_experiments):
        missing = sorted(set(expected_experiments) - set(exp_ids))
        extra = sorted(set(exp_ids) - set(expected_experiments))
        raise SubmissionError(
            f"per_experiment experiment_id set does not match the published reference comparisons "
            f"(missing {len(missing)}, extra {len(extra)})."
        )
    by_exp = {row["experiment_id"]: row for row in per_exp}
    cleaned_per_exp = []
    for eid in expected_experiments:
        row = by_exp[eid]
        clean_row: dict[str, object] = {"experiment_id": eid}
        for key, (lo, hi) in PER_EXP_BOUNDS.items():
            if key not in row:
                raise SubmissionError(f"per_experiment[{eid}] is missing required field {key!r}.")
            clean_row[key] = _check_number(row[key], f"per_experiment[{eid}].{key}", lo, hi, allow_none=True)
        cleaned_per_exp.append(clean_row)

    # Validate aggregate performance block and verify `all` means match per_experiment.
    perf = entry.get("performance")
    if not isinstance(perf, dict):
        raise SubmissionError("performance must be an object with 'all'.")
    sub_block = perf.get("all")
    if not isinstance(sub_block, dict):
        raise SubmissionError("performance.all is required.")
    cleaned_sub: dict[str, dict] = {}
    for metric, (lo, hi) in METRIC_BOUNDS.items():
        m = sub_block.get(metric)
        if not isinstance(m, dict):
            raise SubmissionError(f"performance.all.{metric} is required.")
        mean = _check_number(m.get("mean"), f"performance.all.{metric}.mean", lo, hi, allow_none=True)
        ci_lo = _check_number(m.get("ci95_low"), f"performance.all.{metric}.ci95_low", lo, hi, allow_none=True)
        ci_hi = _check_number(m.get("ci95_high"), f"performance.all.{metric}.ci95_high", lo, hi, allow_none=True)
        n_comp = _check_nonneg_int(m.get("n_comparisons"), f"performance.all.{metric}.n_comparisons")
        n_grp = _check_nonneg_int(m.get("n_groups"), f"performance.all.{metric}.n_groups")
        if ci_lo is not None and ci_hi is not None and ci_lo > ci_hi + 1e-9:
            raise SubmissionError(f"performance.all.{metric} has ci95_low > ci95_high.")
        if mean is not None and ci_lo is not None and ci_hi is not None:
            if not (ci_lo - 1e-6 <= mean <= ci_hi + 1e-6):
                raise SubmissionError(f"performance.all.{metric}.mean lies outside [ci95_low, ci95_high].")
        cleaned_sub[metric] = {
            "mean": mean,
            "ci95_low": ci_lo,
            "ci95_high": ci_hi,
            "n_comparisons": n_comp,
            "n_groups": n_grp,
        }
    cleaned_perf = {"all": cleaned_sub}

    for metric in METRIC_BOUNDS:
        vals = [r[metric] for r in cleaned_per_exp if r[metric] is not None]
        reported = cleaned_perf["all"][metric]
        if reported["n_comparisons"] != len(vals):
            raise SubmissionError(
                f"performance.all.{metric}.n_comparisons ({reported['n_comparisons']}) != "
                f"non-null per_experiment count ({len(vals)})."
            )
        if vals:
            expected_mean = sum(vals) / len(vals)
            if reported["mean"] is None or abs(reported["mean"] - expected_mean) > MEAN_TOLERANCE:
                raise SubmissionError(
                    f"performance.all.{metric}.mean ({reported['mean']}) does not match "
                    f"mean of per_experiment ({expected_mean:.6f})."
                )

    # Validate coverage block.
    cov = entry.get("coverage")
    if not isinstance(cov, dict):
        raise SubmissionError("coverage must be an object.")
    cleaned_cov: dict[str, object] = {}
    for block_name in ("gene_coverage", "responsive_pair_coverage", "no_response_pair_coverage"):
        blk = cov.get(block_name)
        if not isinstance(blk, dict):
            raise SubmissionError(f"coverage.{block_name} is required.")
        scored = _check_nonneg_int(blk.get("scored"), f"coverage.{block_name}.scored")
        total = _check_nonneg_int(blk.get("total"), f"coverage.{block_name}.total")
        if scored > total:
            raise SubmissionError(f"coverage.{block_name}.scored ({scored}) > total ({total}).")
        frac = _check_number(blk.get("fraction"), f"coverage.{block_name}.fraction", 0.0, 1.0, allow_none=(total == 0))
        if total > 0 and frac is not None and abs(frac - scored / total) > 1e-4:
            raise SubmissionError(f"coverage.{block_name}.fraction does not match scored / total.")
        cleaned_cov[block_name] = {"scored": scored, "total": total, "fraction": frac}
    ret = _check_nonneg_int(cov.get("experiments_retained"), "coverage.experiments_retained")
    tot = _check_nonneg_int(cov.get("experiments_total"), "coverage.experiments_total")
    if tot != len(expected_experiments) or ret > tot:
        raise SubmissionError(
            f"coverage.experiments_retained/total ({ret}/{tot}) is inconsistent with {len(expected_experiments)} experiments."
        )
    cleaned_cov["experiments_retained"] = ret
    cleaned_cov["experiments_total"] = tot

    # Validate recovery curve across all expected budgets.
    rec = entry.get("recovery")
    if not isinstance(rec, list):
        raise SubmissionError("recovery must be a list of {budget, mean_recall} objects.")
    rec_by_budget = {}
    for item in rec:
        if not isinstance(item, dict) or "budget" not in item:
            raise SubmissionError("Each recovery item must have 'budget' and 'mean_recall'.")
        b = _check_nonneg_int(item["budget"], "recovery.budget")
        r = _check_number(item.get("mean_recall"), f"recovery[{b}].mean_recall", 0.0, 1.0, allow_none=True)
        rec_by_budget[b] = r
    if set(rec_by_budget) != set(expected_budgets):
        raise SubmissionError(
            f"recovery budgets {sorted(rec_by_budget)} do not match expected budgets {expected_budgets}."
        )
    cleaned_rec = [{"budget": b, "mean_recall": rec_by_budget[b]} for b in expected_budgets]

    return {
        "predictor": predictor_id,
        "name": name.strip(),
        "performance": cleaned_perf,
        "coverage": cleaned_cov,
        "recovery": cleaned_rec,
        "per_experiment": cleaned_per_exp,
    }


def extract_target_predictor(payload: dict, *, baseline_ids: set[str], requested_tool_id: str | None) -> dict:
    if not isinstance(payload, dict):
        raise SubmissionError("Submission JSON root must be an object.")
    if payload.get("schema_version") != 1:
        raise SubmissionError(f"Unsupported schema_version: {payload.get('schema_version')!r} (expected 1).")
    entries = payload.get("main", {}).get("leaderboard")
    if not isinstance(entries, list) or not entries:
        raise SubmissionError("Submission JSON has no predictors under main.leaderboard.")

    by_id = {e.get("predictor"): e for e in entries if isinstance(e, dict) and isinstance(e.get("predictor"), str)}
    if requested_tool_id:
        requested_tool_id = requested_tool_id.strip()
        if requested_tool_id in baseline_ids:
            raise SubmissionError(f"Predictor id {requested_tool_id!r} belongs to an official baseline and cannot be overwritten.")
        if requested_tool_id not in by_id:
            raise SubmissionError(
                f"Predictor id {requested_tool_id!r} was not found in leaderboard.json "
                f"(found: {sorted(by_id)})."
            )
        return by_id[requested_tool_id]

    non_baseline = [e for tid, e in by_id.items() if tid not in baseline_ids]
    if len(non_baseline) != 1:
        found = sorted(tid for tid in by_id if tid not in baseline_ids)
        raise SubmissionError(
            f"Expected exactly 1 new (non-baseline) predictor in leaderboard.json (found {len(non_baseline)}: {found}). "
            "Submit a leaderboard.json from a run containing your single new predictor."
        )
    return non_baseline[0]


def ingest_submission(
    *,
    baseline_path: pathlib.Path,
    submissions_dir: pathlib.Path,
    payload: dict,
    requested_tool_id: str | None,
    display_name: str | None,
    repo_url: str,
    paper_url: str,
    description: str,
    submitted_by: str,
    issue_number: int | None,
    submitted_at: str | None = None,
    skip_network_check: bool = False,
    github_token: str | None = None,
) -> pathlib.Path:
    _, baseline_ids, expected_experiments, expected_budgets = load_baseline_reference(baseline_path)
    raw_entry = extract_target_predictor(payload, baseline_ids=baseline_ids, requested_tool_id=requested_tool_id)
    cleaned = validate_predictor_entry(
        raw_entry, expected_experiments=expected_experiments, expected_budgets=expected_budgets
    )
    tool_id = cleaned["predictor"]
    if tool_id in baseline_ids:
        raise SubmissionError(f"Predictor id {tool_id!r} is reserved for an official baseline.")
    if display_name is not None and display_name != "":
        cleaned["name"] = _validate_display_name(display_name)

    clean_repo = normalize_github_repo_url(repo_url)
    if not skip_network_check:
        verify_public_github_repo(clean_repo, github_token=github_token)

    clean_paper = paper_url.strip()
    if clean_paper and not (clean_paper.startswith("https://") or clean_paper.startswith("http://")):
        raise SubmissionError("Paper / preprint URL must start with https:// or http://.")

    submissions_dir.mkdir(parents=True, exist_ok=True)
    out_path = submissions_dir / f"{tool_id}.json"
    if out_path.exists():
        existing = json.loads(out_path.read_text(encoding="utf-8"))
        prev_author = existing.get("submission", {}).get("submitted_by", "")
        if prev_author and prev_author.lower() != submitted_by.lower():
            raise SubmissionError(
                f"Predictor id {tool_id!r} was already submitted by @{prev_author}. "
                "Choose a distinct predictor id (for example adding a version or lab suffix)."
            )

    record = {
        "schema_version": 1,
        **cleaned,
        "submission": {
            "official_baseline": False,
            "repo_url": clean_repo,
            "paper_url": clean_paper or None,
            "description": description.strip()[:400] if description else "",
            "submitted_by": submitted_by,
            "submitted_at": submitted_at or dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "issue_number": issue_number,
        },
    }
    out_path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return out_path


def _compute_wins_and_best(predictors: list[dict], experiment_ids: list[str]) -> tuple[dict[str, dict[str, int]], list[dict]]:
    """Recalculate experiments ranked first (matching funmirbench.plots tie-break rules)."""
    tool_ids = [p["predictor"] for p in predictors]
    wins = {tid: {"auroc_d05": 0, "spearman_shrunk": 0, "precision_at_50_recall": 0} for tid in tool_ids}
    per_by_tool = {p["predictor"]: {r["experiment_id"]: r for r in p["per_experiment"]} for p in predictors}

    for metric in ("auroc_d05", "spearman_shrunk"):
        for eid in experiment_ids:
            best_tool = None
            best_val = None
            for tid in tool_ids:
                val = per_by_tool[tid][eid].get(metric)
                if val is not None and (best_val is None or val > best_val):
                    best_val = val
                    best_tool = tid
            if best_tool is not None:
                wins[best_tool][metric] += 1

    best_prec_rows = []
    for eid in experiment_ids:
        candidates = []
        for idx, tid in enumerate(tool_ids):
            row = per_by_tool[tid][eid]
            prec = row.get("precision_at_50_recall")
            por = row.get("precision_over_random")
            fp = row.get("false_positives_per_true_positive")
            if prec is not None and por is not None and fp is not None:
                candidates.append((prec, fp, idx, tid, por))
        if not candidates:
            continue
        candidates.sort(key=lambda c: (-c[0], c[1], c[2]))
        prec, fp, _, winner, por = candidates[0]
        wins[winner]["precision_at_50_recall"] += 1
        best_prec_rows.append({
            "experiment_id": eid,
            "predictor": winner,
            "precision_at_50_recall": prec,
            "precision_over_random": por,
            "false_positives_per_true_positive": fp,
        })
    best_prec_rows.sort(key=lambda r: (-r["precision_over_random"], r["experiment_id"]))
    return wins, best_prec_rows


def build_site_data(*, baseline_path: pathlib.Path, submissions_dir: pathlib.Path, out_path: pathlib.Path) -> dict:
    baseline, baseline_ids, expected_experiments, expected_budgets = load_baseline_reference(baseline_path)
    predictors: list[dict] = []

    for entry in baseline["main"]["leaderboard"]:
        predictors.append({
            **entry,
            "submission": {
                "official_baseline": True,
                "repo_url": "https://github.com/BioGeMT/fun-miRBench",
                "paper_url": None,
                "description": "Published baseline predictor evaluated by fun-miREval.",
                "submitted_by": "BioGeMT",
                "submitted_at": None,
                "issue_number": None,
            },
        })

    community: list[dict] = []
    if submissions_dir.is_dir():
        for sub_file in sorted(submissions_dir.glob("*.json")):
            rec = json.loads(sub_file.read_text(encoding="utf-8"))
            if rec.get("predictor") in baseline_ids:
                raise SubmissionError(f"Submission {sub_file.name} collides with baseline id.")
            cleaned = validate_predictor_entry(
                rec, expected_experiments=expected_experiments, expected_budgets=expected_budgets
            )
            cleaned["submission"] = rec["submission"]
            community.append(cleaned)
    community.sort(key=lambda r: (r["submission"].get("submitted_at") or "", r["predictor"]))
    predictors.extend(community)

    wins, best_prec_rows = _compute_wins_and_best(predictors, expected_experiments)
    for p in predictors:
        p["wins"] = wins[p["predictor"]]

    site_payload = {
        "schema_version": 1,
        "generated_at": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "metadata": {
            **baseline["metadata"],
            "predictor_count": len(predictors),
            "baseline_count": len(baseline["main"]["leaderboard"]),
            "community_count": len(community),
            "budgets": expected_budgets,
            "experiment_ids": expected_experiments,
        },
        "predictors": predictors,
        "best_precision_at_50": best_prec_rows,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(site_payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return site_payload


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate submissions and build fun-miREval leaderboard site data.")
    sub = parser.add_subparsers(dest="command", required=True)

    p_ingest = sub.add_parser("ingest", help="Validate and store one community submission.")
    p_ingest.add_argument("--baseline", type=pathlib.Path, default=pathlib.Path("leaderboard/baseline.json"))
    p_ingest.add_argument("--submissions-dir", type=pathlib.Path, default=pathlib.Path("leaderboard/submissions"))
    p_ingest.add_argument("--issue-body-file", type=pathlib.Path, help="Markdown body from a GitHub Issue Form.")
    p_ingest.add_argument("--json-file", type=pathlib.Path, help="Direct path to a leaderboard.json file.")
    p_ingest.add_argument("--tool-id", default="", help="Predictor id to extract (overrides issue form).")
    p_ingest.add_argument("--name", default="", help="Display name (overrides issue form).")
    p_ingest.add_argument("--repo-url", default="", help="Public GitHub repository URL.")
    p_ingest.add_argument("--paper-url", default="", help="Optional paper/preprint URL.")
    p_ingest.add_argument("--description", default="", help="Short predictor description.")
    p_ingest.add_argument("--submitted-by", required=True, help="GitHub username of submitter.")
    p_ingest.add_argument("--issue-number", type=int, default=None)
    p_ingest.add_argument("--skip-network-check", action="store_true")
    p_ingest.add_argument("--github-token-env", default="GITHUB_TOKEN")

    p_build = sub.add_parser("build", help="Rebuild docs/data/leaderboard_site.json from baseline + submissions.")
    p_build.add_argument("--baseline", type=pathlib.Path, default=pathlib.Path("leaderboard/baseline.json"))
    p_build.add_argument("--submissions-dir", type=pathlib.Path, default=pathlib.Path("leaderboard/submissions"))
    p_build.add_argument("--out", type=pathlib.Path, default=pathlib.Path("docs/data/leaderboard_site.json"))

    args = parser.parse_args()
    if args.command == "build":
        data = build_site_data(baseline_path=args.baseline, submissions_dir=args.submissions_dir, out_path=args.out)
        print(f"Built {args.out} with {data['metadata']['predictor_count']} predictors "
              f"({data['metadata']['baseline_count']} baseline, {data['metadata']['community_count']} community).")
        return

    import os
    token = os.environ.get(args.github_token_env) or None
    if args.issue_body_file:
        fields = parse_issue_form(args.issue_body_file.read_text(encoding="utf-8"))
        tool_id = args.tool_id or fields.get("Predictor ID (tool_id in leaderboard.json)", "")
        name = args.name or fields.get("Display name", "")
        repo_url = args.repo_url or fields.get("Public GitHub repository URL", "")
        paper_url = args.paper_url or fields.get("Paper or preprint URL (optional)", "")
        description = args.description or fields.get("Short description (optional)", "") or fields.get("Short description (1-2 sentences)", "")
        raw_json_field = (
            fields.get("leaderboard.json", "")
            or fields.get("leaderboard.json (attach file or paste raw GitHub URL / JSON)", "")
        )
        payload = load_submitted_payload(raw_json_field, github_token=token)
    elif args.json_file:
        tool_id = args.tool_id
        name = args.name
        repo_url = args.repo_url
        paper_url = args.paper_url
        description = args.description
        payload = json.loads(args.json_file.read_text(encoding="utf-8"))
    else:
        raise SubmissionError("Provide either --issue-body-file or --json-file.")

    out_path = ingest_submission(
        baseline_path=args.baseline,
        submissions_dir=args.submissions_dir,
        payload=payload,
        requested_tool_id=tool_id or None,
        display_name=name or None,
        repo_url=repo_url,
        paper_url=paper_url,
        description=description,
        submitted_by=args.submitted_by,
        issue_number=args.issue_number,
        skip_network_check=args.skip_network_check,
        github_token=token,
    )
    print(f"Accepted submission: {out_path}")


if __name__ == "__main__":
    main()
