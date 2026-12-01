# `/bulk-rnaseq-pipeline` — Bulk RNA-seq Downstream Analysis Skill

An interactive Claude Code skill that generates a complete bulk RNA-seq downstream analysis pipeline (tximport → DESeq2 / edgeR → GSEA, optional DTU) as a series of R Markdown reports and SLURM submission scripts, starting from **nf-core/rnaseq `star_salmon` output** and running inside a Singularity container on an HPC cluster. It is the bulk companion to [`/seurat-scrna-pipeline`](../seurat-scrna-pipeline) and picks up where [`/nfcore-rnaseq-setup`](../nfcore-rnaseq-setup) leaves off.

> **Unofficial, AI-agent instructions - not endorsed by nf-core. Review every generated file before submitting. Cluster settings are read from `~/.claude/bioinfo-skills.conf` (see the [root README](../README.md#configure-your-site)).**

---

## Installation

```bash
cp bulk-rnaseq-pipeline.md ~/.claude/commands/
```

Then invoke it in Claude Code:

```
/bulk-rnaseq-pipeline
```

---

## Prerequisites

| Requirement | Notes |
|-------------|-------|
| SLURM scheduler | Partition set via `QUEUE` in the site config |
| Singularity/Apptainer | Loaded via `SINGULARITY_LOAD` in the site config (tested with 3.5) |
| Container image | `BULK_IMAGE` (default `yannvrb56/bulkrnaseq:latest`; Dockerfile in [`containers/bulkrnaseq`](../containers/bulkrnaseq)), SIF stored in `SIF_DIR` |
| Starting data | nf-core/rnaseq `star_salmon` output — per-sample `quant.sf` + multiqc general stats |
| Internet access | Required from the compute node on the first GSEA run (`msigdbr` downloads the gene-set data at runtime) |

The container bundles tximport, DESeq2, edgeR, apeglm, fgsea, msigdbr, GseaVis, DRIMSeq, DEXSeq, stageR, openxlsx, tidyverse, matrixStats, ggrepel, showtext, ComplexHeatmap, plotly, DT, and pandoc.

---

## What the skill does

The skill is a guided wizard that detects your nf-core/rnaseq output, **confirms the library mode**, collects analysis settings, and writes one R Markdown report per stage plus a matching SLURM script. Stages:

### Rmd 01 — Import, Annotation & QC
`tximport` of the per-sample `quant.sf` files to gene level, annotation from nf-core's `salmon.merged.tx2gene.tsv` + a streaming-awk `gene_biotype` map, a curated multiqc QC join, expressed-protein-coding filtering (MPG + `LowExpLowVar`), QC boxplots, and exploratory PCA coloured by both biology and each QC metric. The sample sheet's `Include` and `ExcludeReason` columns drop samples (a reason is required): excluded samples stay in the PCA and leave every later step. Saves a checkpoint RDS.

### Rmd 02 — Differential Expression
Checks the design (missing values, confounding, rank, residual degrees of freedom), builds `dds` (mode-branched — see below) with your design formula, runs DESeq2, and shows dispersion, MA and `summary()` diagnostics. Each contrast (test vs any baseline) gets `lfcShrink(apeglm)` with `padj` computed at the reporting cutoff and the Wald `stat` kept for ranking. Also volcano plots (top-N labelled by `abs(stat)`), a DEG summary table, a multi-sheet supplemental workbook, GEO-ready processed-data matrices, optional counts-of-interest plots and heatmap, and a `deg_checkpoint.rds`.

### Rmd 03 — GSEA *(optional)*
In-R `fgsea` ranked by the DESeq2 Wald statistic, over user-chosen **MSigDB collections** (per-project biology choice — never hardcoded Hallmark), NES plots, leading-edge tables, and optional `GseaVis::gseaNb` enrichment curves.

### Rmd 04 — Differential Transcript Usage *(optional, paired-end only)*
Isoform-proportion changes between two conditions, reusing the same Salmon `quant.sf` files (no new upstream run). Transcript-level re-import (`tximport(txOut = TRUE, countsFromAbundance = "scaledTPM")`), DRIMSeq filtering, DEXSeq testing, and **stageR** two-stage gene/transcript FDR control. Outputs a DTU results workbook and isoform-proportion plots for the top genes. Disabled for 3′ DGE libraries (a 3′ tag carries no isoform information). Isoform-switch consequence annotation (IsoformSwitchAnalyzeR) is intentionally not included — its external predictors generally need internet.

### Summary / client report
A self-contained summary HTML linking every stage report and data deliverable, plus an optional **consolidated client report** Rmd that re-loads saved outputs and embeds all figures/tables as a single portable file (base64, zero external `src`).

---

## The central distinction: paired-end vs 3′ DGE

The single most error-prone part of bulk RNA-seq downstream analysis — the skill detects it from multiqc, **asks you to confirm**, and branches everything on it:

| | Paired-end (standard mRNA) | 3′ DGE (3' tag) |
|---|---|---|
| Length normalisation | **Yes** — transcript length matters | **No** — 3' tag count is length-independent |
| Expression units | **TPM** (`txi$abundance`) → `l2tpm` | **CPM** (edgeR `cpm()`) → `l2cpm` |
| DESeq2 construction | `DESeqDataSetFromTximport(txi, …)` (uses length offset) | `DESeqDataSetFromMatrix(round(txi$counts), …)` (no offset) |
| edgeR used? | No | Yes (`DGEList` → `cpm`) |

Getting the mode wrong silently corrupts every downstream fold change, so it is confirmed before any Rmd is generated.

---

## Output files

| File | Description |
|------|-------------|
| `{date}_{project}_01_import_qc.Rmd` … `_04_dtu.Rmd` | One R Markdown per analysis stage |
| `run_01_import_qc.sh` … `run_04_dtu.sh` | Matching SLURM submission scripts |
| `ref/tx2gene.tsv`, `ref/gene2typesym.tsv` | Staged annotation (transcript→gene, gene→biotype/symbol) |
| `results/{YYYY-MM-DD}_{project}/` | Rendered HTML reports, checkpoint RDS, xlsx tables, GEO matrices, figures |
| `*_supplemental.xlsx`, `*_DEG_summary.xlsx`, `*_GSEA_fgsea.xlsx`, `*_DTU_results.xlsx` | Per-gene table, DEG counts, GSEA leading-edge sheets, DTU gene/transcript tables |
| `{project}_summary_report.html` | Standalone summary with links to all outputs |
| `*_sessionInfo.txt`, `RUN_INFO.txt` | R package versions per stage and a record of the run |

---

## Typical workflow

```bash
# (add `-p <partition>` to each command if QUEUE_ON_CLI=yes)
sbatch run_01_import_qc.sh
# Review 01_import_qc.html — boxplots, PCA (biology vs QC overlays), sample grouping
# To exclude a sample: set Include = No and ExcludeReason in the sample sheet, re-run run_01
sbatch run_02_deg.sh
# Review dispersion and MA plots, summary() output, volcano plots and *_supplemental.xlsx
sbatch run_03_gsea.sh          # if requested
sbatch run_04_dtu.sh           # if requested (paired-end only)
```

---

## Cluster-specific notes

- **Partition**: `QUEUE`. If your cluster ignores the `#SBATCH -p` header, set `QUEUE_ON_CLI=yes` and the skill prints `sbatch -p <partition> script.sh`.
- **Singularity/Apptainer**: loaded with the `SINGULARITY_LOAD` line from the site config
- **Never run R or Singularity on the login node** — use `sbatch` (or `srun`/`salloc` for debugging).
- Packages are baked into the container image (`BULK_IMAGE`) — never `install.packages()` at runtime; rebuild the image to add packages.
- Raw `quant.sf` and nf-core outputs are read-only; all outputs go to `results/{YYYY-MM-DD}_{project}/`.

---

## Key gotchas the skill handles

Hard-won lessons baked into the skill so you don't rediscover them:

- **Library mode** (paired-end vs 3′ DGE) drives both the expression units and the DESeq2 constructor — confirmed up front.
- **`quant.sf` counts are not integers** — always `round(txi$counts, 0)` for DESeq2 / GEO matrices.
- **Prefer nf-core's `salmon.merged.tx2gene.tsv`** for `tx2gene` (exact-matched to the quantified transcripts, no version mismatch).
- **Filtered nf-core GTFs have no top-level `gene` lines** — `gene_biotype` is extracted from `transcript` lines with streaming awk, never `rtracklayer::import` (multi-GB → OOM risk).
- **QC join** drops per-read ` Read 1`/` Read 2` sub-rows and asserts non-NA to catch sample-name mismatches loudly.
- **apeglm drops the `stat` column** — the Wald statistic is copied from `results()` and used as the GSEA ranking metric.
- **`lfcShrink()` is given `res = results(..., alpha = <cutoff>)`** — otherwise its `padj` is computed at the default `alpha = 0.1`.
- **A baseline other than the reference level** is handled by releveling and re-fitting, so `apeglm` still has a coefficient.
- **Seeds and versions** — every Rmd sets a seed (`fgsea` samples at random) and saves `sessionInfo()`.
- **Volcano labelling** ranks by `abs(stat)` (top ~20), not a LFC/padj threshold, to avoid an unreadable wall of labels on large DEG sets.
- **msigdbr** is called with `collection=`/`subcollection=` and downloads data at runtime (needs internet); for mouse it ortholog-maps from the human DB (`db_species = "HS"`).
- **DTU (Rmd 04)** uses transcript-level `scaledTPM` counts through DRIMSeq → DEXSeq → stageR and reports the stageR-adjusted calls; paired-end only.
- **Namespace masking** — load DESeq2/Bioc before tidyverse so dplyr verbs win; `cache = FALSE` in every Rmd (chunks mutate a shared `assembleDat`).

---

## Known limitations

- Starts specifically from nf-core/rnaseq `star_salmon` output (`quant.sf`); other quantifiers require adapting the import step.
- If no GTF is reachable, the `gene_biotype` protein-coding filter is skipped (with a warning).
- GSEA on clusters with offline compute nodes requires running the `msigdbr()` calls once on a node with internet (same image and home directory) before submitting `run_03`.
- The mouse-native MSigDB is not bundled — GSEA uses human→mouse ortholog mapping.
- The DTU model does not adjust for design covariates.
- The contrast loop tests levels of one factor; an interaction term has to be tested by its coefficient name.
- Over-representation analysis (ORA) is not generated.

---

## Tested versions

The R code blocks for sample exclusion, design checks, contrasts, counts-of-interest plots, heatmap and checkpoint were rendered on nf-core/rnaseq 3.26.0 (paired-end) and 3.27.0 (3′ DGE) output with DESeq2 1.50.2. The GSEA, DTU and report stages were not re-tested in that revision.
