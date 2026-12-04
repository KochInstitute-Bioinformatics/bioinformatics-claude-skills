# `/seurat-scrna-pipeline` — scRNA-seq Downstream Analysis Skill

An interactive Claude Code skill that generates a complete single-cell RNA-seq downstream analysis pipeline (Seurat v5 / Harmony) as a series of R Markdown reports and SLURM submission scripts, designed to run inside a Singularity container on an HPC cluster.

> **Unofficial, AI-agent instructions - not endorsed by nf-core. Review every generated file before submitting. Cluster settings are read from `~/.claude/bioinfo-skills.conf` (see the [root README](../README.md#configure-your-site)).**

---

## Installation

```bash
cp seurat-scrna-pipeline.md ~/.claude/commands/
```

Then invoke it in Claude Code:

```
/seurat-scrna-pipeline
```

---

## Prerequisites

| Requirement | Notes |
|-------------|-------|
| SLURM scheduler | Partition set via `QUEUE` in the site config |
| Singularity/Apptainer | Loaded via `SINGULARITY_LOAD` in the site config (tested with 3.5) |
| Container image | `SC_IMAGE` (default `yannvrb56/r4_6_0_python3_singlecell_visium:latest`), SIF stored in `SIF_DIR`; Azimuth references in `AZIMUTH_REFS_DIR` |
| Starting data | Per-sample Seurat RDS, CellRanger output, or a merged/integrated RDS |
| Internet access | Required from compute node for scType, Azimuth references, and msigdbr |

The container bundles Seurat v5, Harmony, scDblFinder, SingleR, scType, edgeR, DESeq2, clusterProfiler, enrichplot, msigdbr (26.x), LIANA, limma, and pandoc.

---

## What the skill does

The skill is a guided wizard that detects your input data, collects analysis settings, and writes one R Markdown report per processing stage plus a matching SLURM script for each. Stages:

### Rmd 01 — Data Import & QC
Per-sample processing: Ensembl→symbol gene name conversion (if needed), QC metrics (mitochondrial, plus hemoglobin and ribosomal fractions for information), MAD-based per-sample thresholds (rule of the ToolUniverse single-cell skill: raw MAD, 5 on log genes and UMIs both tails, 3 on mitochondrial reads upper tail only, with a 20% ceiling and a 200-gene minimum; no mito floor, so check the limit at the QC gate), QC plots before any removal, and scDblFinder (the doublet caller) per sample. Cells that fail the thresholds are **flagged, not removed**. Saves one RDS per sample with all cells and the flags, plus a per-sample QC table. The skill then stops at a **QC gate**: it shows the table, flags samples that stand out, says what removing flagged cells and doublets would change, and asks before anything is removed.

### Rmd 02 — Merge & QC Review
Merges all samples, manual cell-cycle scoring, rough clustering **for QC inspection only** (no integration), and removes only the cells you approved at the QC gate (flagged cells and/or doublets — never whole clusters), listing them in `QC_removed_cells.csv`. Saves the filtered object.

### Rmd 03 — Integration
SCTransform on split layers → PCA → **Harmony** integration → clustering and UMAP on the first 30 dimensions → UMAP before and after Harmony → known-marker dot plot → FindAllMarkers. Generates the **ACT** cluster input file for the CellVision online annotation tool only if you choose to use that external service. Includes checkpoints for the expensive SCT+PCA and FindAllMarkers steps; the markers checkpoint is recomputed when the clusters or test settings change.

### Rmd 04 — Cell Type Assignment
Consensus annotation across **SingleR** (one or two references), **scType** (organ-level tissue context), **Azimuth**, and **ACT** (optional). Produces a per-cluster comparison table and consensus vote (clusters under 20 cells flagged), plus an auto-generated `RenameIdents` scaffold for review.

### Rmd 05 — Final Annotation & Differential Abundance
Applies the user's reviewed cell type labels, annotated UMAPs, marker dot plots, proportion tables, and **differential abundance testing** (propeller, implemented via limma) for each requested comparison.

### Rmd 06 — Differential Gene Expression *(optional)*
Pseudobulk **edgeR** (quasi-likelihood) per cell type and requested comparison (recommended for ≥2 replicates/condition; optional sample covariates; only the two groups of a comparison enter each model) or Wilcoxon `FindMarkers`. Includes targeted gene-list dot plots for curated pathways.

### Rmd 07 — Gene Set Enrichment Analysis *(optional)*
**GSEA** (clusterProfiler / fgsea) on DEG results, ranked by the test statistic of the DE method (`stat`). **MSigDB collections are chosen per project based on biological context** (Hallmark, canonical pathways, GO:BP, immunologic signatures, cell-type signatures, oncogenic, TF targets).

### Rmd 08 — Ligand–Receptor Analysis *(optional)*
Intercellular communication inference with **LIANA** (MouseConsensus / Consensus resource) on the full integrated object, filtered to sender/receiver cell types of interest.

### Summary HTML report
A self-contained Bootstrap page summarising study design, QC, integration, and annotation, with links to each individual report and the final Seurat object.

---

## Output files

| File | Description |
|------|-------------|
| `{date}_{project}_01_dataImport.Rmd` … `_08_LR_LIANA.Rmd` | One R Markdown per analysis stage |
| `run_01_dataImport.sh` … `run_08_LR_LIANA.sh` | Matching SLURM submission scripts |
| `qc_rds/` | Per-sample Seurat objects with all cells and QC flags |
| `results/{YYYY-MM-DD}_{project}/` | Rendered HTML reports, RDS objects, xlsx tables, figures, `QC_adaptive_thresholds.csv`, `QC_removed_cells.csv`, `*_sessionInfo.txt`, `RUN_INFO.txt` |
| `{project}_summary_report.html` | Standalone summary with links to all outputs |

---

## Typical workflow

```bash
# (add `-p <partition>` to each command if QUEUE_ON_CLI=yes)
sbatch run_01_dataImport.sh
# QC gate: review QC_adaptive_thresholds.csv, decide what to remove, set APPLY_QC_FLAGS / REMOVE_DOUBLETS in Rmd 02
sbatch run_02_qc.sh                 # review QC plots, verify cell counts
sbatch run_03_integration.sh        # optional: upload the ACT input to thecellvision.org yourself
sbatch run_04_celltypeAssignment.sh # review annotation_consensus_per_cluster.xlsx
# fill in consensus cell type labels, then:
sbatch run_05_finalAnnotation.sh
# optional downstream analyses:
sbatch run_06_DEG.sh
sbatch run_07_<celltype>_GSEA.sh
sbatch run_08_LR_LIANA.sh
```

---

## Cluster-specific notes

- **Partition**: `QUEUE`. If your cluster ignores the `#SBATCH -p` header, set `QUEUE_ON_CLI=yes` and the skill prints `sbatch -p <partition> script.sh`.
- **Singularity/Apptainer**: loaded with the `SINGULARITY_LOAD` line from the site config
- **Never run R or heavy computation on the login node** — use `sbatch` (or `srun`/`salloc` for debugging).
- Packages are baked into the container image — never `install.packages()` at runtime.

---

## Key gotchas the skill handles

These are hard-won lessons baked into the skill so you don't rediscover them:

- **Ensembl IDs as gene names** silently break `percent.mt`, SingleR, scType, ACT, and Azimuth — converted up front.
- **Seurat v5 API**: `slot=`→`layer=`; `CellCycleScoring`, `as.SingleCellExperiment()`, and `DietSeurat()` call defunct internals — manual equivalents used.
- **Harmony ≥ 1.0**: use `RunHarmony()` directly, not `IntegrateLayers(HarmonyIntegration)`.
- **`dims` is always passed** to `FindNeighbors` and `RunUMAP` (defaults: 10 dimensions and none).
- **Seeds**: `scDblFinder`, `RunHarmony`, `RunUMAP` and `GSEA` are seeded.
- **CellBender** is detected or asked about; the methods wording and the QC gate depend on the answer.
- **Azimuth corrupts gene names** (mouse→human, in place) — downstream gene-expression code loads the pre-Azimuth object.
- **propeller**: `speckle` is not installed — a manual limma reimplementation (arcsine-sqrt + moderated t-test) is used, once per comparison and per sorted cell population. It differs from `speckle::propeller()` defaults (logit transform, `trend = FALSE`).
- **Pseudobulk sums** are computed directly from the counts: `AggregateExpression` renames sample IDs, which silently loses samples in the metadata join.
- **Few replicates:** with 2 samples per group, pseudobulk results are fragile and real genes may be missed.
- **SCT+PCA checkpoint** carries a fingerprint of the raw counts, sample assignment and settings, and keeps the current cell labels when loaded. A checkpoint written by an earlier version is recomputed once.
- **FindAllMarkers checkpoint** carries a fingerprint of the cluster assignment and settings, so a new resolution cannot reuse stale markers.
- **msigdbr 26.x**: uses `collection=`/`subcollection=` (not the deprecated `category=`); for mouse, ortholog-maps from the human DB (`db_species = "HS"`).
- **LIANA v0.1.14** needs a Seurat v3-style assay — the v5 object is rebuilt before running.

---

## Known limitations

- Sample exclusion is not supported yet; the QC gate can only remove cells.
- GSVA and population subclustering appear in the module menu but are not generated yet.
- Ambient RNA correction (SoupX) is only suggested at the QC gate; there is no step for it.
- `msigdbr` downloads the gene sets at runtime, so the first GSEA render needs internet on the compute node.
- Azimuth `pbmcref` (human PBMC) annotates immune clusters well but cannot label epithelial/stromal cells — rely on scType + markers for those.
- Consensus annotation labels are provisional; manual validation against canonical markers is required before publication.
- The mouse-native MSigDB (`db_species = "MM"`) is not bundled in the current image — GSEA uses human→mouse ortholog mapping.
- Word/PowerPoint deliverables are produced via pandoc (`officer` and `python-pptx` are not in the image).

---

## Tested versions

The R code blocks for the QC thresholds and plots, hemoglobin/ribosomal metrics, the approved removal, the clustering and UMAP steps, the before/after Harmony UMAP, the known-marker dot plot, the SCT+PCA and FindAllMarkers checkpoints, propeller, pseudobulk DE and the seeded `scDblFinder` and `GSEA` calls were run on synthetic data in the single-cell image (Seurat 5.2.1, scDblFinder 1.26.7, limma 3.68.5). They have not yet been run on a real project, and the other stages were not re-tested in that revision. The edgeR pseudobulk block was later tested on synthetic data and on one real dataset with 2 samples per group (edgeR 4.10.3); the full Rmd 06 was not rendered.
