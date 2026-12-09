# Rebuild the benchmark tables

This workflow processes the 72 miRNA overexpression comparisons, fits differential-expression models, and builds the per-gene tables used by fun-miRBench. It requires Conda, `uv`, `curl`, `sha256sum`, `sum`, and the tools installed by `environment.yml` (FastQC, fastp, STAR, featureCounts, R, DESeq2 and apeglm).

The full workflow downloads 738 FASTQ files (about 1.3 TB), plus the Ensembl 115 reference genome and annotation. Downloads are checked and can be resumed. To prepare the environment and download references and reads, run these commands from the repository root:

```bash
bash pipelines/processing/setup.sh
bash pipelines/processing/download.sh
bash pipelines/processing/run.sh
```

`setup.sh` creates the Conda environment at `pipelines/processing/work/env`, syncs the Python dependencies with `uv`, checks required tools and retrieves miRBase 22.1 names used to validate experiment configs. Exact tool versions are pinned in `environment.yml`. Set `ENV_PREFIX` to install the Conda environment elsewhere.

`download.sh` fetches the Ensembl 115 soft-masked GRCh38 genome, GTF and reads listed in `configs/fastq_manifest.tsv`. To fetch only the reference files, run:

```bash
bash pipelines/processing/download.sh --references-only
```

Other arguments are passed to `src/download_reads.py`; for example, to download reads for one study:

```bash
bash pipelines/processing/download.sh --study GSE124411
```

`run.sh` skips comparisons that already have a completed fit. The first comparison runs alone to build the shared STAR index; remaining runs execute in parallel. Set `RUN_WORKERS` to change the default of 2 workers. You may pass comparison IDs to run a subset while developing:

```bash
RUN_WORKERS=4 bash pipelines/processing/run.sh GSE124411_OE_miR_150_5p_1
```

Benchmark tables are built only after all 72 comparisons have completed, even when a subset was requested. The output defaults to `data/benchmark_data/`; set `BENCHMARK_DATA_DIR` to choose another location. The output directory must not already exist.

## Processing steps

1. **Download reads and references.** FASTQ files are fetched from ENA and checked against the manifest's MD5 and file size. The genome and GTF are from Ensembl release 115. Files are stored under `data/experiments/raw/`.
2. **Fit each comparison.** For each config, `funmirbench-experiments` runs FastQC, fastp, STAR, featureCounts and DESeq2. A fit is saved as `complete_analysis.rds` with a `run_manifest.json` under `pipelines/processing/work/runs/<timestamp>_<comparison-id>/`. The per-gene DE table is written to `data/experiments/processed/<comparison-id>.tsv`.
3. **Build the gene list.** `src/build_gene_list.py` uses Ensembl 115 to select protein-coding genes with a MANE Select transcript. The fixed list contains 19,226 genes and is stored in `metadata/benchmark_genes.tsv.gz`.
4. **Build benchmark tables.** `src/build_benchmark_data.py` applies `src/label_states.R` to each fit and copies the comparison metadata into the output directory. `pipelines/processing/work/fits.tsv` records the fit file used for each comparison.

The published reruns include unpaired FASTQ files where available, including samples in GSE210778, GSE158317 and both GSE78078 comparisons. GSE115646 configs include TR block information in the model design.

## Comparison configuration

Each `configs/<comparison-id>.yaml` describes one experiment:

- `dataset_id`, `gse`, `mirna_name` and `experiment_type` identify the comparison.
- `source.mode: reads` specifies genome and GTF paths, thread counts and the input read files. Each sample has `sample_id`, `reads_1`, optional `reads_2` and, when needed, a batch value.
- `source.mode: count_matrix` uses `count_matrix_path` and `gene_id_column` instead of read files. In this mode, `comparison.control_columns` and `comparison.treated_columns` name the sample columns; alignment is skipped.
- `metadata` records organism, cell line, treatment and method.

See [`ADD_EXPERIMENT.md`](ADD_EXPERIMENT.md) for examples of adding one comparison without rerunning the full dataset.

## Benchmark table columns

Each comparison table has one row per gene in the 19,226-gene universe. The number of per-sample count columns varies by comparison.

| Columns | Meaning |
|---|---|
| `logFC`, `lfcSE`, `stat`, `PValue`, `FDR` | DESeq2 Wald test against zero; FDR is adjusted over the listed genes. |
| `control_mean_normalized_count`, `treated_mean_normalized_count`, `*_nonzero_samples` | Normalized expression summaries for control and treated samples. |
| `control_normalized_count_<sample>`, `treated_normalized_count_<sample>` | Normalized count for each sample. The means above average these values. |
| `logFC_shrunk`, `lfcSE_shrunk`, `svalue`, `apeglm_conv` | apeglm-shrunken effect, posterior SD, s-value and convergence status. |
| `oriented_logFC`, `oriented_ci95_low/high`, `oriented_logFC_shrunk`, `oriented_ci95_low/high_shrunk` | Effects and 95% intervals oriented so a positive value means movement in the expected target-repression direction. |
| `svalue_<d>` | FSOS s-value against margin `d`, in the direction of repression, for `d00`, `d01`, `d025`, `d05`, `d075`, `d10`, `d15`, `d20` and `d30` (margins 0 to 3). |
| `state_<d>` | `responsive`, `no_response_above_margin` or `unresolved` at the corresponding margin, based on the shrunken effect. |
| `thr_pvalue_d05`, `thr_padj_d05`, `thr_pvalue_d10`, `thr_padj_d10` | One-sided DESeq2 tests against margins 0.5 or 1.0 using the unshrunken effect; FDR is adjusted over the listed genes. |
| `state_raw_d05`, `state_raw_d10` | Earlier response labels based on the unshrunken effect, retained for comparison. |
| `eligible`, `ineligible_reason`, `analysis_status` | Whether an estimate is usable and, if not, why (for example, an unfitted gene or Cook's outlier). |

Genes with zero counts in all samples retain a row but have no statistics.

### Response states

The primary benchmark uses `state_d05`, with a minimum effect margin of 0.5 on the log2 scale:

- **`responsive`:** the oriented shrunken effect is positive and the FSOS s-value against the margin is below 0.05, unless the entire oriented shrunken 95% interval is below the margin. The s-value is calculated over the listed genes.
- **`no_response_above_margin`:** the entire oriented shrunken 95% interval is below the margin. This rule takes precedence over the s-value and includes genes that move in the opposite direction.
- **`unresolved`:** all other genes. They are not treated as negatives in the benchmark.

The raw labels use the one-sided DESeq2 margin test at FDR < 0.05 for responsiveness; a gene is a no-response gene when its raw 95% interval is below the margin.

### Normalization

Each comparison is normalized against its own controls. DESeq2 size factors are calculated relative to the geometric mean of control counts, then rescaled to have a geometric mean of 1 among controls. Thus, control normalized counts do not depend on treated samples, and a control shared across comparisons has the same normalized counts in each.

## Comparison metadata and flags

The output `comparisons.tsv` contains one row per comparison, including the design, dependency group, `action` (`keep` or `flag`) and `flags`. Dependency groups identify comparisons that share controls or samples and are used for grouped bootstrap intervals. Human RNA-seq samples not used by any comparison are listed with role `not_used`.

Flags do not remove comparisons. Results should be reported both across all comparisons and across unflagged comparisons.

| Flag | Rule |
|---|---|
| `low_depth` (set aside) | Median counted reads per sample below 100,000. |
| `global_shift` | Median log2 fold change outside ±0.15. |
| `most_genes_changed` | More than 75% of genes have FDR < 0.05. |
| `gc_shift` | Spearman correlation between log2 fold change and CDS GC outside ±0.3. |
| `qc_samples_k_of_n` | At least `k` samples have STAR unique mapping below 60% or featureCounts assignment below 20%. |

The current dataset keeps 49 comparisons and flags 23. Sixteen comparisons have a GC shift, seven have QC-flagged samples (five are GSE115646), and GSE168484 is flagged for most genes changing. GSE115646 libraries have substantial multimapping but 7–10 million assigned reads per sample.

## Provenance

The Zenodo benchmark tables were built on 2026-11-05 from reruns using this pipeline's reads, references and tools, with size factors estimated from control samples.
