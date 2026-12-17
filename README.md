# fun-miRBench

fun-miRBench evaluates miRNA target predictors against gene-expression changes in miRNA overexpression (OE) experiments. The benchmark uses a fixed set of protein-coding genes and reports how well predictor scores rank responsive genes.

## Quick start

Requirements: Python 3.10 or later and [uv](https://docs.astral.sh/uv/).

```bash
git clone https://github.com/BioGeMT/fun-miRBench.git
cd fun-miRBench
python -m pip install uv
uv sync
uv run funmirbench-download-data
uv run funmirbench --config benchmark.yaml
```

The download command fetches the benchmark tables and standardized scores for the default predictors. Existing files are kept; pass `--force` to replace them with the current Zenodo versions. The benchmark writes a timestamped run directory under `results/` by default.

## Choose a benchmark run

`benchmark.yaml` controls the input tables, experiments, predictors, evaluation settings and output directory. Paths are relative to the YAML file. The default configuration includes all OE comparisons and these predictors: TargetScan family scores, miRDB, microT-CNN, miRBind2 and miRAW.

Edit `experiments` to filter comparisons by columns in `comparisons.tsv` (AND across columns, OR among values in a list). Edit `predictors.tool_id` to select tools. To use the separate configuration prepared for the publication run:

```bash
uv run funmirbench --config benchmark.publication.yaml
```

### Publication pair-set plots

The optional publication analysis regenerates comparable FPS, IPS and
predictor-specific ranking figures from the **current** response states and
the comparisons selected by the run, without rebuilding RNA-seq tables:

```bash
uv run funmirbench --config benchmark.publication.yaml --pair-set-plots
```

Combine with `--gene-property-plots` (after installing that extra) for 3′UTR
length and conservation distributions. The new `pair_set_results/` directory
contains `per_comparison.tsv`, `summary.tsv`, `ranked_first.tsv`, and six PNGs
under `plots/` (`fps`, `ips`, and `own_scored` each have a `_ranking.png` and
`_original_metrics.png`). The three ranking plots are also appended to
`REPORT.pdf`. Existing FPS outputs and the FPS recovery analysis are unchanged.

- The ranking plots share metric axes and display AUROC, Spearman correlation,
  cognate Spearman above decoys, and experiment wins.
- The original-style plots retain AUROC and Spearman, add average precision
  and the median oriented shrunken effect among the top prediction budget
  (default 100), with ties weighted proportionally. The budget counts all
  selected pairs; unusable effects are excluded from the median, and sets
  smaller than the budget have no top-effect value.
- All metrics use the existing response states and minimum labelled count
  within each evaluated pair set. Control-expression tenths are inherited
  from the full comparison; decoys use the cognate-selected genes, with missing
  decoy scores ranked last. AP depends on responsive prevalence, which is
  exported per comparison.
- Counts and unavailable values are preserved. Wins are counted only when
  all predictors have a defined metric in a comparison; exact ties share one
  win. The summary and win table include both available and matched-comparison
  analyses (the same comparisons have defined metrics across every predictor
  and pair set). The original FPS report's legacy winner convention is unchanged.

**Reuse a finished detailed run:** If the 72-experiment run already contains
`reports/experiments/*/metrics.tsv` and the gene-score exports, regenerate
plots using its saved data, with no benchmark rerun:

```bash
uv run python -m funmirbench.publication_pair_sets --run-dir results/publication/<run>
```

Outputs go to `pair_set_results_from_reports/`. The saved detailed tables
supply AUROC, Spearman and AP; the gene-score exports supply the top-effect
median. Restricted decoy and expression-stratified metrics require a fresh
`--pair-set-plots` run and are intentionally unavailable in this offline mode.
The checked-in `benchmark_results/` contains only FPS aggregate results;
it is not sufficient to recover IPS or predictor-specific metrics.

### 3′UTR plots

Add `--gene-property-plots` to generate 3′UTR length and conservation-score distributions and include both figures in the main report:

```bash
uv run funmirbench --config benchmark.publication.yaml --gene-property-plots
```

Install the optional dependency before using this flag:

```bash
uv sync --extra gene-property-plots
```

The plots use the longest annotated protein-coding 3′UTR per gene and mean phastCons conservation score across that UTR. If needed, the Ensembl 115 GTF is downloaded to the shared cache at `data/common_resources/ensembl/`; the UCSC hg38 phastCons100way BigWig is cached under `data/resources/` and is about 5.5 GB. Figures and `gene_property_values.tsv.gz` plus `gene_property_qc.tsv` are saved under the run's `gene_property_plots/` directory; the figures are also appended to `REPORT.pdf`.

## Outputs

Each run directory contains:

- `REPORT.pdf`: run settings, results, figures, tables and included or skipped comparisons.
- `summary.tsv`, `per_comparison.tsv`: aggregate and per-comparison metrics.
- `coverage.tsv`, `recovery.tsv`, `precision_at_recall.tsv`: prediction coverage and recovery results.
- `leaderboard.json`: main report metrics grouped by predictor, including recovery curves and per-experiment results.
- `plots/`: PNG figures.
- `benchmark_config.yaml`: a copy of the configuration used.
- `reports/` (when `reports.detailed: true`): detailed experiment and predictor reports.

Detailed reports are generated by default in a separate `reports/` tree. Each `reports/experiments/<experiment>/REPORT.pdf` includes classification curves for three pair sets: the Full Pair Set (FPS; every benchmark pair, with missing predictions assigned the lowest rank), the Intersection Pair Set (IPS; pairs scored by every selected predictor), and predictor-specific pairs (pairs scored by that predictor). It also includes enrichment, false-positive burden, top-effect distributions, recovery, gene heatmaps and predictor agreement. The corresponding `metrics.tsv` contains metrics for each pair set. `plots/overview/` contains cross-predictor figures; `plots/predictors/<tool>/` contains predictor-specific figures; `plots/data/` contains compressed TSV coordinates, with gene scores and shared annotations stored once per experiment. Each `reports/experiments/<experiment>/predictors/<tool>/REPORT.pdf` contains the tool's FPS classification curves, score-versus-response scatter and enrichment plot. Set `reports.detailed: false` for a summary-only run. `reports.top_n` sets the top-effect plot budget; `reports.workers` sets the number of report-generation processes.

## How to read the evaluation

- **Gene universe:** every predictor is evaluated against the same 19,226-gene list. A gene without a predictor score ranks last; coverage reports the fraction scored.
- **Response labels:** at the default margin (d=0.5), genes are `responsive`, `no_response_above_margin` or `unresolved`, based on shrunken log2 fold changes and FSOS s-values. Unresolved genes are not treated as negatives.
- **Detailed report pair sets:** FPS contains every benchmark pair; IPS contains pairs scored by every selected predictor; predictor-specific sets contain pairs scored by that predictor. Missing FPS predictions rank last.
- **Ranking metrics:** Spearman correlation with oriented shrunken log2 fold change is reported overall and within control-expression tenths. AUROC compares responsive with no-response genes overall and within expression tenths, where each group has at least 30 genes.
- **Decoy comparison:** each predictor's cognate-miRNA Spearman correlation is compared with the mean for other benchmark miRNAs that have a different nt 2–8 seed. The difference is in Spearman units and is unavailable when no decoys exist.
- **Summaries:** results are shown across all evaluated comparisons. Means have 95% intervals from 2,000 bootstrap samples over dependency groups.

The main report's coverage, ranking and recovery plots summarize these results. Recovery counts the full ranking, including tied scores proportionally; precision at 50% recall is also reported relative to random ranking.

## Inputs and repository layout

- `metadata/`: fixed gene list, miRNA sequences and predictor registry.
- `data/benchmark_data/`: per-comparison gene-expression tables (downloaded or rebuilt).
- `data/predictions/`: standardized predictor scores (downloaded or rebuilt).
- `pipelines/processing/`: workflow for rebuilding expression tables from reads.
- `pipelines/standardized_predictors/`: one data-preparation pipeline per predictor.
- `benchmark_results/`: checked-in report, tables and plots for the 72-experiment reference run.
- `results/`: benchmark run outputs.

Downloaded data and generated run directories under `data/` and `results/` are not tracked by Git. The checked-in `benchmark_results/` contains the report and tables from the 72-experiment reference run. Default benchmark tables are available from [Zenodo record 23988869](https://doi.org/10.5281/zenodo.23988869); the download command also fetches standardized predictor scores registered in `metadata/predictions_info.tsv`.

## Add data

### Add a predictor

A standardized score file is a TSV with `Ensembl_ID`, `Gene_Name`, `miRNA_ID`, `miRNA_Name` and `Score` columns, using Ensembl 115 / GRCh38 and miRBase 22.1 identifiers. Put the file under `data/predictions/`, add its entry to `metadata/predictions_info.tsv`, then include its `tool_id` in the config.

To rebuild a published predictor's scores, run `uv run python pipelines/standardized_predictors/<tool>/pipeline.py`. TargetScan's benchmark entry, `targetscan_family_expanded`, assigns each family score to every member miRNA; the ordinary `targetscan` entry is also available.

| Benchmark entry | Source and score direction |
|---|---|
| `targetscan_family_expanded` | TargetScan v8 context++ cumulative weighted score; lower scores indicate stronger predictions. Each family score is assigned to its member miRNAs. |
| `mirdb_mirtarget` | miRDB 6.0 / MirTarget 4.0; higher scores indicate stronger predictions. |
| `microt_cnn` | microT-CNN all-score predictions; higher scores indicate stronger predictions. |
| `mirbind2` | miRBind2 3′UTR predictions; lower signed repression scores indicate stronger predictions. |
| `miraw` | miRAW site-level predictions, reduced to the highest score per miRNA-gene pair; higher scores indicate stronger predictions. |

### Add an experiment or rebuild tables

Use [`funmirbench-add`](pipelines/processing/ADD_EXPERIMENT.md) to add one OE experiment from reads or a count matrix. To rebuild the full 72-comparison tables from reads, follow the [processing workflow](pipelines/processing/README.md). It requires Conda, R and the listed RNA-seq tools, and downloads about 1.3 TB of FASTQ data.

## Development

Run the unit tests with:

```bash
uv run python -m unittest discover -s tests
```

## License

Code is released under the [MIT License](LICENSE). Benchmark tables on Zenodo are licensed CC BY 4.0.
