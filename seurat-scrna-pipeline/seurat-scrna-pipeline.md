# scRNAseq Downstream Analysis Skill (Seurat v5 / Harmony / HPC)

You are helping the user run single-cell RNA-seq downstream analysis on an HPC cluster using SLURM and Singularity. The container is `{SC_IMAGE}` (default `docker://yannvrb56/r4_6_0_python3_singlecell_visium:latest`), stored as a SIF in `{SIF_DIR}` (`{SIF}` = `{SIF_DIR}/<image name>_<tag>.sif`). Generate R Markdown files (one per processing stage) and a SLURM submission script for each. Walk through the steps below in order. Perform all automated steps (file scans, directory detection) silently before presenting results.

---

## Site configuration (read first)

Before Step 0, read `~/.claude/bioinfo-skills.conf` with `cat` (plain `KEY=value` lines; template: `bioinfo-skills.conf.example` in the skills repo). Do not `source` it. Keys used by this skill:

- `QUEUE` — queue (SLURM partition); empty = omit
- `QUEUE_ON_CLI` — `yes` = also pass the queue option on the submit command (some clusters ignore the queue line in the script header)
- `SINGULARITY_LOAD` — `;`-separated shell statements that make Singularity/Apptainer available
- `SIF_DIR` — where `.sif` images live
- `SC_IMAGE` — Docker URI of the single-cell image (default `docker://yannvrb56/r4_6_0_python3_singlecell_visium:latest`)
- `AZIMUTH_REFS_DIR` — Azimuth reference packages; empty = skip Azimuth
- `WEB_URL_PREFIX` — optional URL prefix for report links

If the file or a needed key is missing, ask the user for the value (an empty answer means "not needed on my system"), use it for this run, and offer to save it to `~/.claude/bioinfo-skills.conf`. Never assume values from another site. Wherever this skill shows `{QUEUE}` etc., substitute the configured value; if `QUEUE` is empty, omit every `-p` / `queue` line. `{PCLI_FLAG}` is defined in the scheduler rules below; use it in every submit command you show the user. Where a line shows `{CONDA_SETUP}`, `{SINGULARITY_LOAD}` or `{RNASEQ_TOOLS_LOAD}`, write each `;`-separated statement on its own line, ending with the guard shown on that line; omit the line when the key is empty.

<!-- SCHEDULER:BEGIN rules -->
**Scheduler.** Besides the keys above, read `SCHEDULER` (`slurm`, `pbs`, `sge`, `lsf` or `local`), `QUEUE`, `QUEUE_ON_CLI`, `MAX_TIME`, `MAX_MEM_GB`, `MAX_CPUS` and `PBS_FLAVOR` (`pbspro`, the default, or `torque`). `SLURM_PARTITION` and `SLURM_PARTITION_ON_CLI` are older names: read them as `QUEUE` and `QUEUE_ON_CLI` when the new names are absent.
- Trim and lowercase `SCHEDULER`. When it is missing, or is not one of the five values, ask (numbered: 1. slurm · 2. pbs · 3. sge · 4. lsf · 5. local). Never assume `slurm`.
- The scripts in this skill are written in SLURM form. For any other scheduler, rewrite every `#SBATCH` line and every `sbatch`, `squeue`, `scancel`, `sacct`, `srun` or `salloc` command through the table below, converting units as the table says. When a construct has no row, stop and say `No row for <construct> in the scheduler table`; never drop an option silently.
- Clamp every request to `MAX_TIME`, `MAX_MEM_GB` and `MAX_CPUS` when they are set (compare times after converting `D-HH:MM:SS` to seconds). A job that must run longer than `MAX_TIME` (a Nextflow head job) is requested with `MAX_TIME`, and you tell the user to resubmit with `-resume` or to pick a longer queue.
- `local`: write no header lines and no scheduler commands, list the scripts in the order to run them (`bash a.sh && bash b.sh`), and for a Nextflow head job recommend `nohup bash script.sh > script.log 2>&1 &` or `tmux`. The Nextflow executor is `local`.
- `{PCLI_FLAG}` is the queue option of the submit command (`-p Q ` for `sbatch`, `-q Q ` for `qsub` and `bsub`); it is empty unless `QUEUE_ON_CLI` is `yes` and `QUEUE` is not empty. An empty `QUEUE` means no queue line and no queue option on any scheduler.
<!-- SCHEDULER:END rules -->

<!-- SCHEDULER:BEGIN table -->
| SLURM construct | pbs | sge | lsf | local |
|---|---|---|---|---|
| `#SBATCH -J NAME` | `#PBS -N NAME` | `#$ -N NAME` | `#BSUB -J NAME` | omit |
| `#SBATCH -p Q` | `#PBS -q Q` | `#$ -q Q` | `#BSUB -q Q` | omit |
| `#SBATCH -N 1` | part of the `select` line | omit | omit | omit |
| `#SBATCH -n N` or `-c N` | `#PBS -l select=1:ncpus=N:mem=Mgb` (one line with the memory) | `#$ -pe smp N` | `#BSUB -n N` and `#BSUB -R "span[hosts=1]"` | omit |
| `#SBATCH --mem=MG` | `mem=Mgb` in the `select` line | `#$ -l h_vmem=XG` where X = M / N (per slot) | `#BSUB -M MB` and `#BSUB -R "rusage[mem=MB]"` where MB = M * 1024 (the unit is a site setting; say so) | omit |
| `#SBATCH -t D-HH:MM:SS` | `#PBS -l walltime=HH:MM:SS` (hours = 24 * D + HH) | `#$ -l h_rt=HH:MM:SS` | `#BSUB -W HH:MM` | omit |
| `#SBATCH -o FILE` (`%j` in FILE is the job id) | `#PBS -o FILE` and `#PBS -j oe` (drop `%j`) | `#$ -o FILE` and `#$ -j y` (`%j` becomes `$JOB_ID`) | `#BSUB -o FILE` (`%j` becomes `%J`) | run as `bash script.sh > FILE 2>&1` (drop `%j`) |
| `#SBATCH --mail-type=END,FAIL` with `--mail-user=A` | `#PBS -m ae` and `#PBS -M A` | `#$ -m ea` and `#$ -M A` | `#BSUB -N` and `#BSUB -u A` | omit |
| `sbatch SCRIPT` | `qsub SCRIPT` | `qsub SCRIPT` | `bsub < SCRIPT` | `bash SCRIPT` |
| `sbatch --parsable SCRIPT` (prints the job id) | `qsub SCRIPT` (prints the id) | `qsub -terse SCRIPT` | `bsub < SCRIPT`, id from `sed -n 's/^Job <\([0-9]*\)>.*/\1/p'` | not applicable |
| `sbatch --dependency=afterok:ID SCRIPT` | `qsub -W depend=afterok:ID SCRIPT` | `qsub -hold_jid ID SCRIPT` | `bsub -w "done(ID)" < SCRIPT` | run after the previous script succeeded (`&&`) |
| `sbatch --dependency=afterany:ID1:ID2 SCRIPT` (runs when the jobs ended, whatever their status) | `qsub -W depend=afterany:ID1:ID2 SCRIPT` | `qsub -hold_jid ID1,ID2 SCRIPT` | `bsub -w "ended(ID1) && ended(ID2)" < SCRIPT` | run after the previous scripts, whatever their status (`;`) |
| `--kill-on-invalid-dep=yes` | omit | omit | omit | omit |
| `squeue -u $USER` | `qstat -u $USER` | `qstat -u $USER` | `bjobs` | `jobs` |
| `scancel ID` | `qdel ID` | `qdel ID` | `bkill ID` | `kill` |
| `sacct` | `qstat -x` | `qacct -j ID` | `bhist -l ID` | not applicable |
| `srun` or `salloc` (debugging) | `qsub -I` | `qrsh` | `bsub -Is bash` | run directly |
| Nextflow `executor = 'slurm'` and `-profile slurm` | `pbspro` (`pbs` when `PBS_FLAVOR=torque`) | `sge` | `lsf` | `local` |
<!-- SCHEDULER:END table -->

**Safety notice — tell the user once at the start:** "These are unofficial, AI-agent instructions and are not endorsed by nf-core. Review every generated samplesheet, config and script before submitting anything."

---

## Step 0 — Working directory and constants

Run `pwd` to record `{CWD}`. Derive:
- `{WD_NAME}` = basename of `{CWD}`
- `{TODAY_YYMMDD}` = today's date as `YYMMDD` (Rmd file names)
- `{TODAY_ISO}` = today's date as `YYYY-MM-DD` (results folder)
- `{RESULTS_DIR}` = `{CWD}/results/{TODAY_ISO}_{WD_NAME}`

Inform the user:
```
Working directory : {CWD}
Results will go to: {RESULTS_DIR}
```

---

## Step 1 — Email address

Ask: "What email address should SLURM use for job notifications?"

---

## Step 2 — Verify Singularity image

```bash
ls {SIF} 2>/dev/null
```

- **Found**: proceed silently.
- **Not found**: stop and tell the user to pull it on a compute node first (`singularity pull {SIF} {SC_IMAGE}`).

---

## Step 3 — Detect input data structure

**Auto-detect silently:**

```bash
# Pre-converted Seurat RDS per sample (most common starting point)
find {CWD} -maxdepth 8 -name "*filtered_matrix.seurat.rds" 2>/dev/null | head -20

# CellRanger multi per_sample_outs
find {CWD} -maxdepth 8 -name "sample_filtered_feature_bc_matrix" -type d 2>/dev/null | head -10

# Standard CellRanger count
find {CWD} -maxdepth 8 -name "filtered_feature_bc_matrix" -type d 2>/dev/null | head -10

# Features file for gene symbol mapping
find {CWD} -maxdepth 10 -name "features.tsv.gz" 2>/dev/null | head -3

# CellBender outputs (ambient-RNA-corrected counts)
find {CWD} -maxdepth 8 -iname "*cellbender*" 2>/dev/null | head -5
```

Tell the user what was found. Ask: "Where would you like to start?"

1. **From per-sample Seurat RDS files** (CellRanger Multi output, already converted)
2. **From raw CellRanger output** (filtered_feature_bc_matrix directories)
3. **From a merged/QC-filtered RDS** — skip to integration
4. **From an integrated RDS** — skip to cell type annotation

Store as `{ENTRY_POINT}`.

**CellBender:** if the CellBender search found files, say so and ask the user to confirm that the counts used here are CellBender-corrected. If it found nothing, ask: "Were the counts ambient-RNA-corrected (e.g. CellBender)? [yes / no / not sure]". Store `{CELLBENDER}` as yes or no (`not sure` counts as no). The methods wording and the QC gate depend on it.

**If starting from Seurat RDS (option 1):** Note the path to the `features.tsv.gz` file — it is needed for Ensembl ID → gene symbol conversion (Step 7).

---

## Step 4 — Sample discovery and metadata

**Auto-detect samples** based on entry point. Show the user a table of detected samples. Ask for:
1. The condition/group for each sample
2. Which cell populations were sorted (e.g. CD45+, EpCAM+, GFP+) — this affects annotation reference choice
3. Optional sample-level covariates to adjust for in the DEG models (e.g. `Sex`, `Batch`). Each must have one value per sample. Store them as columns of the sample metadata and in `{COVARS}` (empty if none).

Validate: conditions cannot have spaces. Warn if all samples are in one condition (no DEG possible).

Store as `{SAMPLE_META}`.

---

## Step 5 — Organism

Ask: "What organism?"
1. Mouse (*Mus musculus*) — mitochondrial `^mt-`, hemoglobin `^Hb[ab]-`, ribosomal `^Rp[sl][0-9]+[axy]?[0-9]?$`
2. Human (*Homo sapiens*) — mitochondrial `^MT-`, hemoglobin `^HB[ABDEGMQZ][0-9]?$`, ribosomal `^RP[SL][0-9]+[AXY]?[0-9]?$`
3. Other — ask for the MT prefix (hemoglobin and ribosomal patterns optional; skip them if not given)

Store as `{MT_PATTERN}`, `{HB_PATTERN}`, `{RIBO_PATTERN}` and `{ORGANISM}`.

**QC thresholds — ask:**
The defaults follow the ToolUniverse single-cell QC guidance (`references/scrna_qc.md`): MAD-based, distribution-aware limits, not fixed cut-offs. MAD means the **raw** median absolute deviation (R's `mad(x, constant = 1)`, no 1.4826 factor).
1. "How many MADs for the gene and UMI limits? Default 5, on log1p(`nFeature_RNA`) and log1p(`nCount_RNA`), both tails; genes are never below 200." Store `{NMADS_COUNTS}` (and `{MIN_GENES}`, default 200).
2. "How many MADs for mitochondrial reads? Default 3, upper tail only." Store `{NMADS_MT}`.
3. "Mitochondrial ceiling? Default 20%; raise it for mito-rich tissue such as heart, liver or brown fat." Store `{MT_CEILING}`.
Doublets are always called with scDblFinder, per sample (no choice to ask).

---

## Step 6 — Clustering resolution

Ask: "What clustering resolution(s)?"
1. Default (0.4)
2. Single custom value
3. Multiple values (e.g. 0.3, 0.5, 0.8) — generate `clustree` plot

Store as `{RESOLUTION}`.

---

## Step 7 — Annotation references

SingleR, scType and Azimuth are always run; ACT only if the user agrees (below). The other choices are which references to use.

**SingleR reference — always ask two things:**

1. Primary immune reference: `ImmGenData()` (mouse) or `HumanPrimaryCellAtlasData()` (human)
2. If the dataset contains **non-immune populations** (epithelial, fibroblasts, endothelial etc.): also run `MouseRNAseqData()` (mouse) or `BlueprintEncodeData()` (human) as a second SingleR reference — these cover broader cell types that ImmGen/HPCA miss.

**scType tissue context:** Ask: "What tissue context should scType use? (e.g. Intestine, Lung, Liver, Brain, Immune system)" — do NOT use "Mouse" or "Human" as the tissue; use organ-level context. Full list in the ScTypeDB.

**Azimuth reference:** Ask which reference to use. Common: `pbmcref` (PBMC/immune), `bonemarrowref`, `lungref`, `kidneyref`, `heartref`, `mousecortexref`. Say `none` to skip. Note: `pbmcref` is a human PBMC reference and is poor for epithelial/stromal cell types.

**ACT (external web tool) — always ask:** "ACT is an online tool: you would upload the cluster marker gene lists from your data to https://www.thecellvision.org/celltype/. Use it? [yes / no]". Do not assume. The skill never uploads anything itself; with `no`, no ACT file is written.

**Known markers — ask (optional):** "Marker genes for the cell types you expect? (gene symbols)". They are added to the marker dot plot in Rmd 03.

Store as `{SINGLER_REF1}`, `{SINGLER_REF2}` (or NULL), `{SCTYPE_TISSUE}`, `{AZIMUTH_REFERENCE}`, `{USE_ACT}`, `{EXPECTED_MARKERS}`.

---

## Step 8 — Downstream analysis menu

**Differential abundance (propeller) is always run** in Rmd 05 — no need to ask. It needs ≥2 biological replicates per condition; warn if not met.

Ask: "Which DEG comparisons?" (each as test vs reference, e.g. `Treated vs Control`; with 3+ conditions list every pair wanted) and "Which method: pseudobulk or Wilcoxon FindMarkers?"
Recommend pseudobulk (edgeR) when ≥2 biological replicates per condition. Wilcoxon `FindMarkers` treats cells as independent replicates, so its p-values are not valid for comparing conditions; present those results as exploratory and rank by effect size. Store the pairs as `{DEG_COMPARISONS}` (a list of `c(test, ref)`); the differential-abundance step uses the same pairs.

Ask which optional downstream modules to generate (multi-select):
1. **GSEA** (clusterProfiler / fgsea / msigdbr) on DEG results — ranked by the test statistic. Ask which cell type(s) to rank, **and which MSigDB collections to test** — this depends on the biology and should be chosen per project. Offer (multi-select), with guidance:
   - **H** — Hallmark, 50 broad programs. Good default baseline for any study.
   - **C2:CP** — canonical pathways (Reactome, KEGG, WikiPathways, PID, BioCarta). Best for signalling / metabolic / pathway-level questions.
   - **C5 GO:BP** — Gene Ontology Biological Process. Broad functional coverage.
   - **C7:IMMUNESIGDB** — immunologic perturbation signatures. For immune-focused studies.
   - **C8** — cell-type signatures. For lineage / differentiation questions.
   - **C6** — oncogenic signatures. For cancer / tumour studies.
   - **C3:TFT** — transcription-factor target sets. For regulatory / TF-activity questions.
   Store the chosen collections as `{GSEA_COLLECTIONS}` (a list of `collection`/`subcollection` pairs).
2. **GSVA** (per-cell or pseudobulk gene-set scores) — Hallmark / custom gene sets. *Not generated by this skill yet: if chosen, say so and offer to write it as a follow-up.*
3. **Ligand-receptor (LIANA)** — intercellular communication. Ask which sender and receiver cell types are of interest.
4. **Population subclustering** — extract one lineage (e.g. myeloid) and re-cluster. *Not generated by this skill yet: if chosen, say so and offer to write it as a follow-up.*

Note: `msigdbr`, `clusterProfiler` and `enrichplot` are in the container image (`msigdbr` 26.1.0 when last checked). `msigdbr` downloads the gene sets at runtime on first use (into `~/.cache/R/msigdbr`), so the first GSEA render needs internet on the compute node. Packages are added by rebuilding the image, never by a runtime `install.packages()`.

---

## Step 9 — SLURM resources

Ask: "How much memory/time?"
1. Small (< 10k cells) — 32G, 4h, 8 CPUs
2. Medium (10k–50k cells) — 64G, 8h, 16 CPUs
3. Large (> 50k cells) — 128G, 12h, 32 CPUs
4. Custom

For Rmd 02 QC (rough clustering only, no integration): can use half the resources of the integration step.

---

## Step 10 — Project name / author

Ask for author name and project title for Rmd headers.

---

## Step 11 — Generate Rmd 01: Data Import & QC

Write `{TODAY_YYMMDD}_{WD_NAME}_01_dataImport.Rmd`:

**Every stage Rmd (01–08 and the report)** ends with this chunk (`{NN}` = stage number, or `report`), so the package versions of each run are kept:
```r
si <- sessionInfo()
writeLines(capture.output(si), file.path(OUT, "{WD_NAME}_{NN}_sessionInfo.txt"))
si
```

Key sections:
1. **Gene symbol conversion** (if starting from Seurat RDS with Ensembl IDs): load `features.tsv.gz` to build an Ensembl → symbol map, then after loading each RDS extract the counts matrix, rename rows from Ensembl IDs to gene symbols using `make.unique(feat_map$gene_symbol[match(ens_ids, feat_map$ensembl_id)])`, and rebuild with `CreateSeuratObject(counts = counts_mat)`. Do this BEFORE calculating percent.mt — otherwise `^mt-` will match nothing and all cells will show 0% MT.
2. Add metadata: `orig.ident`, `Condition`, `CellPop`, `percent.mt`, `percent.hb`, `percent.ribo`, `l2.n_feature`, `l2.n_count`. The hemoglobin and ribosomal fractions are for information only (blood contamination, low-complexity cells); they never flag cells on their own:
   ```r
   obj[["percent.mt"]]   <- PercentageFeatureSet(obj, pattern = "{MT_PATTERN}")
   obj[["percent.hb"]]   <- PercentageFeatureSet(obj, pattern = "{HB_PATTERN}")
   obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "{RIBO_PATTERN}")
   ```
3. **MAD-based per-sample QC thresholds** (rule of the ToolUniverse single-cell skill, `scripts/scrna_qc.py`). Genes and UMIs: outside median ± `NMADS_COUNTS` raw MADs on the log1p scale, both tails; genes also below `MIN_GENES`. Mitochondrial reads: above median + `NMADS_MT` raw MADs (upper tail only) or above `MT_CEILING`, so a uniformly degraded sample cannot pass just because all its cells look alike. A MAD of 0 flags nothing for that metric. The raw MAD is not R's default (`mad()` multiplies by 1.4826), so 3 raw MADs equal about 2 `mad()` units. This rule has no mitochondrial floor: when the median `percent.mt` is low (about 2% in cultured fibroblasts) the limit can fall near 3%, and when it is near 0 everywhere (for example CellBender-corrected counts) it would flag most cells with any mitochondrial reads. Check the limit at the QC gate and say so if it looks too tight for the tissue:
   ```r
   NMADS_COUNTS <- {NMADS_COUNTS}; NMADS_MT <- {NMADS_MT}   # from Step 5
   MT_CEILING <- {MT_CEILING}; MIN_GENES <- {MIN_GENES}     # percent; genes
   rawmad <- function(x) median(abs(x - median(x)))
   lf <- log1p(obj$nFeature_RNA); lc <- log1p(obj$nCount_RNA)
   mf <- rawmad(lf); mc <- rawmad(lc); mm <- rawmad(obj$percent.mt)
   min_feat <- if (mf == 0) 0   else expm1(median(lf) - NMADS_COUNTS * mf)
   max_feat <- if (mf == 0) Inf else expm1(median(lf) + NMADS_COUNTS * mf)
   min_umi  <- if (mc == 0) 0   else expm1(median(lc) - NMADS_COUNTS * mc)
   max_umi  <- if (mc == 0) Inf else expm1(median(lc) + NMADS_COUNTS * mc)
   max_mt   <- min(if (mm == 0) Inf else median(obj$percent.mt) + NMADS_MT * mm, MT_CEILING)
   ```
   **Flag the cells that fail; do not remove them here.** Removal happens in Rmd 02 only after the user approves it (QC gate below):
   ```r
   obj$qc_low_features  <- obj$nFeature_RNA < max(min_feat, MIN_GENES)
   obj$qc_high_features <- obj$nFeature_RNA > max_feat
   obj$qc_low_counts    <- obj$nCount_RNA   < min_umi
   obj$qc_high_counts   <- obj$nCount_RNA   > max_umi
   obj$qc_high_mt       <- obj$percent.mt   > max_mt
   obj$qc_flag          <- obj$qc_low_features | obj$qc_high_features | obj$qc_low_counts |
                           obj$qc_high_counts | obj$qc_high_mt
   ```
4. **scDblFinder** (the doublet caller of this skill; Scrublet is not used), run per sample, via direct SCE construction (never use `as.SingleCellExperiment()` or `DietSeurat()` — both call defunct `PackageCheck()`). Score the cells that pass item 3; flagged cells get `NA`. Doublets are flagged and, after the QC gate, dropped; very high counts alone are not a reason to call a cell a doublet:
   ```r
   ok <- !obj$qc_flag
   counts_mat <- GetAssayData(obj, assay = "RNA", layer = "counts")[, ok]
   sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts_mat))
   set.seed(42)                       # scDblFinder simulates doublets at random
   sce <- scDblFinder(sce)
   m <- match(colnames(obj), colnames(sce))
   obj$scDblFinder.class <- as.character(sce$scDblFinder.class)[m]
   obj$scDblFinder.score <- sce$scDblFinder.score[m]
   ```
5. **QC plots before any removal**, per sample: the count–mitochondrial scatter and the gene-count histogram with the thresholds drawn, flagged cells coloured. Use `fig.width=7, fig.height=5, out.width="50%", fig.show="hold"` so the plots tile two per row:
   ```r
   print(ggplot(obj@meta.data, aes(nCount_RNA, percent.mt, colour = qc_flag)) +
     geom_point(size = 0.3, alpha = 0.5) + scale_x_log10() +
     geom_hline(yintercept = max_mt, linetype = 2) + labs(title = sid) + theme_bw())
   print(ggplot(obj@meta.data, aes(nFeature_RNA, fill = qc_flag)) + geom_histogram(bins = 80) +
     geom_vline(xintercept = c(max(min_feat, MIN_GENES), max_feat), linetype = 2) + labs(title = sid) + theme_bw())
   ```
6. Save **every** cell of each sample, flags included, to `qc_rds/{sample_id}.seurat.rds` using exact sample IDs as filenames.
7. Save `QC_adaptive_thresholds.csv`, one row per sample (start from `QC_summary <- NULL`, add one row per sample):
   ```r
   QC_summary <- rbind(QC_summary, data.frame(
     sample_id = sid, n_cells = ncol(obj),
     n_low_features = sum(obj$qc_low_features), n_high_features = sum(obj$qc_high_features),
     n_low_counts = sum(obj$qc_low_counts), n_high_counts = sum(obj$qc_high_counts),
     n_high_mt = sum(obj$qc_high_mt), n_flagged = sum(obj$qc_flag),
     n_doublets = sum(obj$scDblFinder.class == "doublet", na.rm = TRUE),
     med_umi = median(obj$nCount_RNA), med_genes = median(obj$nFeature_RNA), med_mt = median(obj$percent.mt),
     med_hb = median(obj$percent.hb), med_ribo = median(obj$percent.ribo),
     min_feat = max(min_feat, MIN_GENES), max_feat = max_feat, min_umi = min_umi, max_umi = max_umi, max_mt = max_mt))
   ```

**QC gate — stop after Rmd 01 has run and before generating or running Rmd 02.** Read `QC_adaptive_thresholds.csv` and show the user the per-sample table. Flag samples that stand out from the others (few cells, low median UMIs or genes, high flagged or doublet fraction, high median hemoglobin in a non-blood tissue). Say what removing the flagged cells and the doublets would change, per sample (cells before → after). If `{CELLBENDER}` is no, say that the counts are not ambient-RNA-corrected and ask whether to check for it (markers of abundant cell types, or hemoglobin, appearing in clusters where they do not belong); SoupX is in the image and needs the raw matrix. Correcting counts changes the data, so report what it would change and ask first; this skill has no SoupX step yet. Then ask: "Remove the flagged cells? Remove the doublets?" Store the answers as `{APPLY_QC_FLAGS}` and `{REMOVE_DOUBLETS}` (`TRUE`/`FALSE`). Never set either to `TRUE` without the answer.

---

## Step 12 — Generate Rmd 02: Merge & QC Review

**This Rmd is for QC review only. No Harmony integration here.**

Write `{TODAY_YYMMDD}_{WD_NAME}_02_qc.Rmd`:

Key sections:
1. **Load samples**: Use `list.files(file.path(CWD, "qc_rds"), pattern = "\\.seurat\\.rds$")`. After loading, immediately verify the count matches expected: `cat("Loaded", length(seurat_objects), "samples — expected {N_SAMPLES}\n")`. If the count is wrong, stop and investigate before continuing (stale files from previous runs can contaminate the merge).
2. **Cell cycle scoring**: Manual approach — `CellCycleScoring` calls defunct `slot=` API internally. Use:
   ```r
   norm_data <- GetAssayData(merged, assay = "RNA", layer = "data")
   s_present <- intersect(s.genes, rownames(norm_data))
   merged$S.Score <- colMeans(norm_data[s_present, , drop = FALSE])
   ```
3. **Rough clustering** for QC visualisation: `split(RNA, orig.ident)` → `SCTransform(glmGamPoi)` → `RunPCA` → `RunUMAP` → `FindClusters(resolution = 0.8)`. This is for inspection only — the integration Rmd will redo SCT from scratch.
4. **QC plots**: DimPlot by rough.clusters, FeaturePlot for percent.mt / nFeature / doublet score, VlnPlot, cluster QC table with flagged % and doublet % per cluster; also colour by `qc_flag`. Check whether the flagged cells form their own clusters (low genes and UMIs, high or very low mitochondrial reads: dying cells or empty droplets) or are spread over normal clusters (the limit may be too tight for this tissue); say which at the QC review.
5. **Apply the removals the user approved at the QC gate** (Step 11). Define the two constants at the top of the Rmd, written as `FALSE` until the gate is answered, then set from `{APPLY_QC_FLAGS}` and `{REMOVE_DOUBLETS}`. **Never remove whole clusters** — only per-cell removal is appropriate; the cluster plots are for informational review, not for deciding which clusters to exclude.
   ```r
   APPLY_QC_FLAGS  <- FALSE   # set from the QC gate answer
   REMOVE_DOUBLETS <- FALSE   # set from the QC gate answer
   is_doublet <- !is.na(merged$scDblFinder.class) & merged$scDblFinder.class == "doublet"
   remove <- rep(FALSE, ncol(merged))
   if (APPLY_QC_FLAGS)  remove <- remove | merged$qc_flag
   if (REMOVE_DOUBLETS) remove <- remove | is_doublet
   write.csv(data.frame(cell = colnames(merged)[remove], sample = merged$orig.ident[remove],
                        qc_flag = merged$qc_flag[remove], doublet = is_doublet[remove]),
             file.path(OUT, "QC_removed_cells.csv"), row.names = FALSE)
   cat("Removing", sum(remove), "of", ncol(merged), "cells\n")
   merged <- subset(merged, cells = colnames(merged)[!remove])
   ```
6. **Gene-level filter**: keep if `rowSums(cm > 0) >= 3` OR `rowMeans(cm) >= 0.005`.
7. Save `seurat.filtered.rds`.

---

## Step 13 — Generate Rmd 03: Integration

Write `{TODAY_YYMMDD}_{WD_NAME}_03_integration.Rmd`:

Key sections:
1. Load `seurat.filtered.rds`.
2. **SCT+PCA checkpoint** — saves the expensive SCTransform+PCA so re-runs (e.g. to change resolution) skip straight to Harmony. The checkpoint stores a fingerprint of the raw counts (with their gene and cell names), each cell's sample and the settings, and is recomputed when any of them changes. Cell metadata is taken from the current object, so labels edited since the checkpoint are kept. An older checkpoint without a fingerprint is recomputed once:
   ```r
   CHECKPOINT <- file.path(OUT, "checkpoint_sct_pca.rds")
   sp <- list(method = "glmGamPoi", npcs = 50)
   sct_key <- rlang::hash(list(
     lapply(Layers(seurat.filtered[["RNA"]], search = "counts"),
            function(l) LayerData(seurat.filtered, assay = "RNA", layer = l)),
     setNames(as.character(seurat.filtered$orig.ident), colnames(seurat.filtered)),
     sp))
   chk <- NULL
   if (file.exists(CHECKPOINT)) {
     chk <- readRDS(CHECKPOINT)
     if (!identical(chk@misc$sct_key, sct_key)) {
       cat("Stale SCT checkpoint (counts, cells, samples or settings changed) — recomputing\n")
       chk <- NULL
     }
   }
   if (is.null(chk)) {
     DefaultAssay(seurat.filtered) <- "RNA"
     seurat.filtered[["SCT"]] <- NULL
     seurat.filtered[["RNA"]] <- split(seurat.filtered[["RNA"]], f = seurat.filtered$orig.ident)
     seurat.filtered <- SCTransform(seurat.filtered, method = sp$method, verbose = FALSE)
     seurat.filtered <- RunPCA(seurat.filtered, npcs = sp$npcs, verbose = FALSE)
     seurat.filtered@misc$sct_key <- sct_key
     saveRDS(seurat.filtered, CHECKPOINT)
   } else {
     seurat.filtered <- AddMetaData(chk, seurat.filtered@meta.data)   # keep labels edited since the checkpoint
   }
   rm(chk)
   ```
3. **Harmony integration** using `RunHarmony` directly (do NOT use `IntegrateLayers(HarmonyIntegration)` — it calls `harmony::HarmonyMatrix` which is not exported in harmony >= 1.0):
   ```r
   cat("PCA rows:", nrow(Embeddings(seurat.filtered, "pca")),
       "| Object cells:", ncol(seurat.filtered), "\n")
   set.seed(42)
   seurat.integrated.harmony <- RunHarmony(
     seurat.filtered,
     group.by.vars  = "orig.ident",
     reduction      = "pca",
     reduction.save = "harmony",
     verbose        = FALSE
   )
   ```
   The diagnostic print confirms the PCA and metadata dimensions match before calling RunHarmony. If they don't match, it indicates a data integrity problem (e.g. a stale file was loaded in Rmd 02) — fix the data, not the code.
4. Neighbours, clusters and UMAP on the first 30 Harmony dimensions. Always pass `dims`: `FindNeighbors` defaults to 10 dimensions and `RunUMAP` stops without `dims`. Show `ElbowPlot(seurat.filtered, ndims = 50)` beside it, and change `DIMS` only with the user's agreement. With several resolutions, pass them all to `FindClusters`, draw the `clustree` plot and keep the chosen one:
   ```r
   DIMS <- 1:30
   seurat.integrated.harmony <- JoinLayers(seurat.integrated.harmony, assay = "RNA")
   seurat.integrated.harmony <- FindNeighbors(seurat.integrated.harmony, reduction = "harmony",
                                              dims = DIMS, verbose = FALSE)
   seurat.integrated.harmony <- FindClusters(seurat.integrated.harmony, resolution = {RESOLUTION}, verbose = FALSE)
   seurat.integrated.harmony$harmony.clusters <- Idents(seurat.integrated.harmony)   # the column Rmd 05 reads
   set.seed(42)
   seurat.integrated.harmony <- RunUMAP(seurat.integrated.harmony, reduction = "harmony", dims = DIMS,
                                        reduction.name = "umap.harmony", verbose = FALSE)
   ```
5. UMAP plots: by cluster, by Condition, by CellPop, by orig.ident (sample). Also compare **before and after Harmony** by sample, so the user can judge whether integration was needed and whether it removed too much:
   ```r
   set.seed(42)
   seurat.integrated.harmony <- RunUMAP(seurat.integrated.harmony, reduction = "pca", dims = DIMS,
                                        reduction.name = "umap.unintegrated", verbose = FALSE)
   patchwork::wrap_plots(
     DimPlot(seurat.integrated.harmony, reduction = "umap.unintegrated", group.by = "orig.ident") + ggtitle("Before Harmony (PCA)"),
     DimPlot(seurat.integrated.harmony, reduction = "umap.harmony", group.by = "orig.ident") + ggtitle("After Harmony"))
   ```
   Samples that already overlap before Harmony mean little correction was needed. If a condition is confounded with sample, say that Harmony on `orig.ident` can remove part of the biological difference.
5b. **Known-marker dot plot by cluster**, for checking annotations later. A default panel of lineage markers (human symbols, converted to mouse capitalisation for mouse) plus the user's `{EXPECTED_MARKERS}`; markers absent from the object are dropped:
   ```r
   canon <- c("PTPRC", "CD3E", "CD4", "CD8A", "NKG7", "CD79A", "MS4A1", "CD68", "LYZ",
              "EPCAM", "KRT8", "COL1A1", "PDGFRA", "PECAM1")
   if ("{ORGANISM}" == "Mus musculus") canon <- stringr::str_to_title(canon)   # CD3E -> Cd3e
   canon <- unique(c(canon, c({EXPECTED_MARKERS})))                        # user markers, quoted; none if empty
   canon <- canon[canon %in% rownames(seurat.integrated.harmony)]
   DotPlot(seurat.integrated.harmony, features = canon, group.by = "harmony.clusters", assay = "RNA") +
     RotatedAxis()
   ```
6. **FindAllMarkers checkpoint** — saves the slow FindAllMarkers result for re-use when tweaking ACT format or gene count. The checkpoint stores a fingerprint of every cell's cluster and of the test settings, and is recomputed when either changes (a new resolution, new filters, other parameters). An older checkpoint without a fingerprint is recomputed once:
   ```r
   MARKERS_CHECKPOINT <- file.path(OUT, "all.markers.rds")
   mp <- list(only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, test.use = "wilcox")
   marker_key <- rlang::hash(list(Idents(seurat.integrated.harmony), mp))
   all.markers <- NULL
   if (file.exists(MARKERS_CHECKPOINT)) {
     chk <- readRDS(MARKERS_CHECKPOINT)
     if (identical(attr(chk, "marker_key"), marker_key)) {
       all.markers <- chk
     } else {
       cat("Stale markers checkpoint (clusters or settings changed) — recomputing\n")
     }
     rm(chk)
   }
   if (is.null(all.markers)) {
     DefaultAssay(seurat.integrated.harmony) <- "RNA"
     all.markers <- FindAllMarkers(seurat.integrated.harmony, only.pos = mp$only.pos,
                                   min.pct = mp$min.pct, logfc.threshold = mp$logfc.threshold,
                                   test.use = mp$test.use, verbose = FALSE)
     attr(all.markers, "marker_key") <- marker_key
     saveRDS(all.markers, MARKERS_CHECKPOINT)
   }
   ```
7. **ACT input file** (only if `{USE_ACT}` is yes; otherwise skip this item and write no ACT file) — format: one line per cluster, `cluster_X: gene1, gene2, ...` (up to 200 genes, sorted by significance). This is what the ACT online tool at https://www.thecellvision.org/celltype/ expects:
   ```r
   act_lines <- all.markers %>%
     filter(p_val_adj < 0.05) %>%
     group_by(cluster) %>%
     arrange(p_val_adj, desc(avg_log2FC)) %>%
     slice_head(n = 200) %>%
     ungroup() %>%
     mutate(Cluster = paste0("cluster_", cluster)) %>%
     group_by(Cluster) %>%
     summarise(genes = paste(gene, collapse = ", "), .groups = "drop") %>%
     arrange(as.integer(sub("cluster_", "", Cluster))) %>%
     mutate(line = paste0(Cluster, ": ", genes))
   writeLines(act_lines$line, file.path(OUT, "ACT_cluster_input_harmony.txt"))
   ```
8. Save `seurat.filtered.rds` and `seurat.integrated.harmony.rds`.

---

## Step 14 — Generate Rmd 04: Cell Type Assignment

Write `{TODAY_YYMMDD}_{WD_NAME}_04_celltypeAssignment.Rmd`:

**Annotation order: SingleR → scType → Azimuth (last)**. Azimuth's `RunAzimuth` converts mouse→human gene names in-place, corrupting SCT scale.data that scType needs.

**Critical**: `RunAzimuth` permanently overwrites the RNA assay rownames (e.g. `Ptprc` → `PTPRC`). This means `seurat.annotated.rds` (saved after Azimuth) has human gene names, while `all.markers.rds` (from FindAllMarkers in Rmd 03) retains the original gene names. Any downstream Rmd that needs gene expression (DotPlot, FeaturePlot, FindMarkers) must load `seurat.integrated.harmony.rds`, not `seurat.annotated.rds`.

Key sections:
1. **SingleR** — build SCE directly (not via DietSeurat):
   ```r
   counts_mat    <- GetAssayData(seurat.integrated.harmony, assay = "RNA", layer = "counts")
   logcounts_mat <- log1p(t(t(counts_mat) / colSums(counts_mat)) * 1e4)
   sce <- SingleCellExperiment::SingleCellExperiment(
     assays = list(counts = counts_mat, logcounts = logcounts_mat))
   ```
   Run SingleR once per reference (ImmGen/HPCA for immune cells; MouseRNAseqData/BlueprintEncode if non-immune populations present). Store results as separate metadata columns: `singler_immgen_main`, `singler_immgen_fine`, `singler_broad_label`.

2. **scType** — use `GetAssayData(assay = "SCT", layer = "scale.data")` for the score matrix. Set tissue to `{SCTYPE_TISSUE}` (organ-level, not "Mouse"/"Human"). Wrap in `tryCatch` since it requires internet access.

3. **Azimuth** — `RunAzimuth(reference = "{AZIMUTH_REFERENCE}")`. Wrap in `tryCatch`. Adds `predicted.celltype.l1`, `predicted.celltype.l2`, `predicted.celltype.l2.score`.

4. **ACT output loading** (only if `{USE_ACT}` is yes) — load `ACT_Annotationresults_top10.txt` from `{RESULTS_DIR}` if present; graceful fallback if missing. Parse: `filter(Order == 1)`, strip `cluster_` prefix from Cluster column.

5. **Comparison table** per cluster — one row per cluster, majority label from each tool.

6. **Consensus vote** across all tools that ran. Flag clusters as `uncertain` if `n_agree < 3`; if fewer than 3 tools ran (no ACT, no Azimuth), every cluster is `uncertain` — say so in the report. Add `n_cells` per cluster and flag clusters with fewer than 20 cells as `small` (too few cells for a reliable label). Write `annotation_consensus_per_cluster.xlsx`, and tell the user to check the labels against the known-marker dot plot from Rmd 03.

7. **RenameIdents scaffold** — auto-generate and `cat()` a ready-to-paste `RenameIdents()` call from consensus labels. Leave the actual call commented out (`# TODO`) for user review.

8. Cell type proportions per condition.

9. Save `seurat.annotated.rds`.

---

## Step 15 — Generate Rmd 05: Final Annotation (always)

After the user has reviewed `annotation_consensus_per_cluster.xlsx` from Rmd 04, they provide a tab-separated file (e.g. `harmony.clusters_consensus.txt`) with two columns — `harmony.clusters` and `consensus` — mapping each cluster number to their chosen cell type label.

Write `{TODAY_YYMMDD}_{WD_NAME}_05_finalAnnotation.Rmd`:

Key sections:
1. **Load `seurat.integrated.harmony.rds`** — NOT `seurat.annotated.rds`. The integrated object retains original gene names (pre-Azimuth), which are required for DotPlot and marker gene lookup. The annotated object has Azimuth-converted human gene names and cannot be used for gene expression visualisation.
2. Read the consensus txt file: `read.table(..., header = TRUE, sep = "\t")`.
3. Apply `RenameIdents` from the consensus mapping and store as `seurat[["celltype"]]`.
4. **UMAP plots**: overall by celltype, split by Condition, split by CellPop.
5. **Top 4 markers per cell type** from `all.markers.rds` (saved in Rmd 03):
   - Map cluster numbers → cell types using the consensus file
   - `group_by(celltype) %>% arrange(p_val_adj, desc(avg_log2FC)) %>% slice_head(n = 4)`
   - **Always filter marker genes to those present in the object** before calling DotPlot:
     `marker_genes <- marker_genes[marker_genes %in% rownames(seurat)]`
     Genes from `all.markers.rds` that were removed by the gene-level QC filter in Rmd 02 will cause `FetchData()` to abort with "None of the requested variables were found" if not filtered.
6. **DotPlot** — order cell types meaningfully (immune → epithelial → stromal). Use `scale_colour_distiller(palette = "RdBu", direction = -1)`.
7. Cell type proportions per condition (stacked bar). Also write per-sample, per-condition, and group-mean proportion tables to xlsx.
8. **Differential abundance — propeller via limma** (always run if ≥2 replicates/condition). **`speckle` is NOT in the image; `limma` is** — use a manual reimplementation of Phipson et al. (2022): arcsine-sqrt-transform per-sample proportions, then a limma moderated t-test.
   ```r
   library(limma)
   propeller_limma <- function(metadata, celltype_col, sample_col, group_col, ref_group, test_group) {
     # as.character() to drop unused factor levels — subsetting to a CellPop keeps
     # phantom levels that create empty rows and break the design matrix.
     samp  <- as.character(metadata[[sample_col]])
     ctype <- as.character(metadata[[celltype_col]])
     grp_v <- as.character(metadata[[group_col]])
     keep  <- grp_v %in% c(ref_group, test_group)       # this comparison's two groups only
     samp <- samp[keep]; ctype <- ctype[keep]; grp_v <- grp_v[keep]
     prop <- unclass(table(samp, ctype)); prop <- prop / rowSums(prop)
     grp  <- factor(grp_v[match(rownames(prop), samp)], levels = c(ref_group, test_group))
     if (any(table(grp) < 2)) stop("propeller needs at least 2 samples per group: ",
                                   paste(names(table(grp)), table(grp), collapse = ", "))
     y   <- asin(sqrt(t(prop)))                         # cell types x samples (limma = genes x samples)
     fit <- eBayes(lmFit(y, model.matrix(~grp)), trend = TRUE, robust = TRUE)
     res <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
     ref_p  <- colMeans(prop[grp == ref_group,  rownames(res), drop = FALSE])
     test_p <- colMeans(prop[grp == test_group, rownames(res), drop = FALSE])
     data.frame(celltype = rownames(res), prop_ref = round(ref_p, 4), prop_test = round(test_p, 4),
                prop_ratio = round(test_p / pmax(ref_p, 1e-6), 3), t_stat = round(res$t, 3),
                P.Value = signif(res$P.Value, 3), FDR = signif(res$adj.P.Val, 3), row.names = NULL)
   }
   ```
   Run it **for each `c(test, ref)` pair in `{DEG_COMPARISONS}`** (the `test_group` / `ref_group` arguments) and **separately per sorted CellPop** (e.g. CD45 and EpCAM each) — proportions are compositional within a fraction, so mixing fractions is meaningless. Add a `comparison` column when stacking the tables; write them to `propeller_results.xlsx`. The transform (arcsine square root) and `eBayes(trend = TRUE, robust = TRUE)` follow the earlier versions of this skill; `speckle::propeller()` defaults to a logit transform with `trend = FALSE`, so results are not interchangeable with it.
   Plot as a volcano with **`log2(prop_ratio)`** on the x-axis (`prop_ratio` is test/ref proportion) and `-log10(FDR)` on the y-axis; colour by `FDR < 0.05`.
9. Save as `seurat.annotated.rds` (overwrites the Azimuth-corrupted version with the clean annotated object).

SLURM resources: 64G, 8 CPUs, 2h — no heavy computation, just loading and plotting.

---

## Step 16 — Generate Rmd 06: DEG (if requested)

*(Only if user did not skip DEG in Step 8.)*

Write `{TODAY_YYMMDD}_{WD_NAME}_06_DEG.Rmd`. Load `seurat.annotated.rds`, set `DefaultAssay = "RNA"`, `JoinLayers(assay = "RNA")` first.

**Pseudobulk edgeR — the recipe that works.** Define `PADJ_SIG` and `LFC_SIG` once (first line of the block), then loop over each cell type and each `c(test, ref)` pair in `{DEG_COMPARISONS}`; `sub` is the Seurat object of one cell type (after `JoinLayers`), `covars` is `{COVARS}`:
```r
PADJ_SIG <- 0.05; LFC_SIG <- 0.25
pseudobulk_deg <- function(sub, test, ref, covars = character(0), min_cells = 10) {
  sid <- as.character(sub$orig.ident)
  # sum raw counts per sample; the columns keep the exact sample IDs
  cnt  <- GetAssayData(sub, assay = "RNA", layer = "counts")
  bulk <- as.matrix(cnt %*% Matrix::t(Matrix::fac2sparse(factor(sid))))
  meta <- unique(sub@meta.data[, c("orig.ident", "Condition", covars), drop = FALSE])
  stopifnot(!anyDuplicated(meta$orig.ident))      # Condition and covariates must be constant within a sample
  rownames(meta) <- meta$orig.ident
  meta  <- meta[colnames(bulk), , drop = FALSE]
  ncell <- as.integer(table(sid)[colnames(bulk)])
  keep  <- meta$Condition %in% c(test, ref) & ncell >= min_cells   # only this comparison's groups
  bulk <- bulk[, keep, drop = FALSE]; meta <- meta[keep, , drop = FALSE]
  meta$Condition <- factor(meta$Condition, levels = c(ref, test))
  for (v in covars) if (is.character(meta[[v]])) meta[[v]] <- factor(meta[[v]])
  meta <- droplevels(meta)
  if (nrow(meta) < 4 || any(table(meta$Condition) < 2)) return(NULL)   # skip this cell type
  design <- as.formula(paste("~", paste(c(covars, "Condition"), collapse = " + ")))
  mm <- model.matrix(design, meta)
  if (qr(mm)$rank < ncol(mm) || nrow(mm) <= ncol(mm)) {
    message("Design not estimable for this cell type (confounded covariate or too few samples) — skipped")
    return(NULL)
  }
  y <- edgeR::DGEList(counts = round(bulk), group = meta$Condition)
  y <- y[edgeR::filterByExpr(y, group = meta$Condition), , keep.lib.sizes = FALSE]
  y <- edgeR::normLibSizes(y)
  fit <- edgeR::glmQLFit(y, mm, robust = TRUE)                                 # estimates the dispersion itself
  qlf <- edgeR::glmQLFTest(fit, coef = paste0("Condition", test))
  tab <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
  data.frame(gene = rownames(tab), log2FoldChange = tab$logFC, stat = sign(tab$logFC) * sqrt(tab$F),
             pvalue = tab$PValue, padj = tab$FDR, logCPM = tab$logCPM, row.names = NULL)
}
```
- **Why not `AggregateExpression`:** it renames the columns (`_` becomes `-`, and a name that starts with a digit gets a `g` prefix), and a `gsub` back corrupts IDs that really contain a hyphen, so the metadata join silently loses samples. Summing the counts directly keeps the IDs exact.
- **Only the two groups of the comparison enter each model.** With 3+ conditions a single `factor(levels = c(ref, test))` would turn the other samples into `NA` and the fit would stop.
- `round(bulk)` — the summed counts are rounded (ambient-corrected counts are not integers). If `{CELLBENDER}` is yes, these are CellBender-corrected counts, not raw (state this in any methods text); if no, they are not ambient-RNA-corrected (say that instead).
- Require **≥10 cells per sample** for that cell type; skip the cell type if fewer than 4 samples (or <2 per group) survive.
- **Columns:** `log2FoldChange` is edgeR's logFC, `stat` the signed square root of the quasi-likelihood F statistic, `padj` the FDR, `logCPM` the average expression. With only 2 samples in a group, say in the report that the results are fragile and real genes may be missed.
- Do not shrink the fold changes. For a plot or top-gene list, label significant genes only and consider a `logCPM` floor (e.g. > 3) so low-expressed genes are not labelled.
- Covariates are optional (`{COVARS}`); with none, the model is `~ Condition`. If the design is not estimable the cell type is skipped with a message — tell the user which ones, and do not drop a covariate without asking.
6. Write one CSV per cell type and comparison: `DEG/{CellPop}__{celltype}__{test}_vs_{ref}_edgeR.csv` (keep every column the function returns). The `stat` column is needed for GSEA ranking.
7. Significance: `padj < PADJ_SIG & abs(log2FoldChange) > LFC_SIG`. Write a `DEG_summary.xlsx` (per cell type and comparison: samples per group, n_up / n_down). Record the edgeR version through `sessionInfo()`: edgeR results can change between versions.

**Wilcoxon alternative** (if <2 replicates): `FindMarkers(test.use = "wilcox")` per cell type, `DefaultAssay = "RNA"`, `JoinLayers` first. It treats cells as independent replicates, so the p-values are overstated for a condition comparison: label the output exploratory, rank by effect size, and say so in the report.

**Targeted gene-list visualisation** (optional, very useful): for curated pathway gene lists, `DotPlot(sub, features = genes, group.by = "Condition") + coord_flip()`, filtering `genes <- genes[genes %in% rownames(sub)]` first.

---

## Step 17 — Generate Rmd 07: GSEA (if requested)

Write `{TODAY_YYMMDD}_{WD_NAME}_07_<celltype>_GSEA.Rmd`. Requires `msigdbr`, `clusterProfiler`, `enrichplot`, which are in the image (Step 8).

1. Load the cell type's DEG CSV. **Rank by the test statistic (`stat`)**, not log2FC — it captures effect size and significance together:
   ```r
   ranked <- deg %>% filter(!is.na(stat), !is.na(gene)) %>%
     distinct(gene, .keep_all = TRUE) %>% arrange(desc(stat))
   gene_ranks <- setNames(ranked$stat, ranked$gene)
   ```
2. Gene sets via `msigdbr`. **Use the current API** (the image has msigdbr 26.x): `collection=` / `subcollection=`, NOT the deprecated `category=` / `subcategory=`. **For mouse, use `db_species = "HS", species = "Mus musculus"`** — the mouse-native database (`db_species = "MM"`) is not installed, so msigdbr ortholog-maps the human DB to mouse symbols (returns the `gene_symbol` column in mouse symbols). Loop over the user's `{GSEA_COLLECTIONS}`:
   ```r
   get_sets <- function(coll, subcoll = NULL) {
     msigdbr(db_species = "HS", species = "{ORGANISM}",
             collection = coll, subcollection = subcoll) %>%
       dplyr::select(gs_name, gene_symbol)
   }
   # e.g. H -> get_sets("H"); GO:BP -> get_sets("C5","GO:BP");
   #      immune -> get_sets("C7","IMMUNESIGDB"); pathways -> get_sets("C2","CP:REACTOME")
   ```
   (For human data, drop `species`/use `species = "Homo sapiens"`.)
3. `GSEA()` once per collection, with `set.seed(42)` immediately before each call (the p-values come from random sampling). **Do not set `nPerm`** — clusterProfiler defaults to `method = "multilevel"` (fgsea), which ignores `nPerm` and is both faster and more accurate than the obsolete fixed-permutation approach:
   ```r
   set.seed(42)
   gsea_res <- GSEA(gene_ranks, TERM2GENE = sets, minGSSize = 10, maxGSSize = 500, pAdjustMethod = "BH")
   ```
4. Filter significant at `p.adjust < 0.05`. NES dot plots (colour by direction), and `gseaplot2` enrichment curves for top hits.
5. **`gseaplot2` chunks need `fig.width >= 14`** or the p-value table is cropped on the right.
6. Export leading-edge genes (`core_enrichment`) per significant set to xlsx, one sheet per collection.

---

## Step 18 — Generate Rmd 08: Ligand-Receptor / LIANA (if requested)

Write `{TODAY_YYMMDD}_{WD_NAME}_08_LR_LIANA.Rmd`. Load `seurat.annotated.rds`.

1. **LIANA v0.1.14 requires a Seurat v3 `Assay`, not v5 `Assay5`.** `as(obj[["RNA"]], "Assay")` fails on split layers ("subscript out of bounds"). Rebuild the object instead:
   ```r
   seurat <- JoinLayers(seurat)
   options(Seurat.object.assay.version = "v3")
   seurat <- CreateSeuratObject(
     counts    = GetAssayData(seurat, assay = "RNA", layer = "counts"),
     meta.data = seurat@meta.data)
   seurat <- NormalizeData(seurat)
   Idents(seurat) <- seurat$celltype
   ```
2. **Run on the full integrated object** (all cell types), then filter results to sender/receiver cell types of interest. Do NOT subset before running.
3. Resource: `"MouseConsensus"` for mouse (native symbols, no homolog conversion) or `"Consensus"` for human. The ligand column in the resource is **`source_genesymbol`** (not `genesymbol_intercell_source`).
4. `liana_wrap(seurat, resource = "MouseConsensus", expr_prop = 0.1)` then `liana_aggregate()`. Lower `aggregate_rank` = more methods agree the interaction is active.
5. Filter `source %in% SENDERS, target %in% RECEIVERS`; `liana_dotplot(...)`. Run per condition separately if comparing.
6. Annotate prioritised interactions by downstream programme where biologically known (e.g. Il1b→Il1r1 = NF-κB; Il6/Osm→Il6st = STAT3; Areg/Egf→Egfr = proliferation).

---

## Step 19 — Generate SLURM scripts

One script per Rmd. SLURM template:

```bash
#!/bin/bash
#SBATCH -N 1
#SBATCH -n {CPUS}
#SBATCH --mem={MEM}
#SBATCH -t {TIME}
#SBATCH -p {QUEUE}
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user={USER_EMAIL}
#SBATCH -o {LOG_FILE}

CWD={CWD}
OUT={RESULTS_DIR}
SIF={SIF}
R_LIBS={AZIMUTH_REFS_DIR}   # omit R_LIBS lines and the extra --bind if AZIMUTH_REFS_DIR is empty

mkdir -p ${OUT}
{SINGULARITY_LOAD}
export SINGULARITYENV_R_LIBS_USER=${R_LIBS}

singularity exec \
    --bind ${CWD}:${CWD} \
    --bind ${R_LIBS}:${R_LIBS} \
    ${SIF} \
    Rscript -e "rmarkdown::render(
        '${CWD}/{RMD_FILE}',
        output_dir    = '${OUT}',
        knit_root_dir = '${CWD}'
    )"
```

In each script, save the render's exit status right after `singularity exec` (`status=$?`), append a dated section to `${OUT}/RUN_INFO.txt` (date, host, job id if there is one, container image, Rmd rendered, seed 42), and end with `exit $status` so a failed render still fails the job. If a `repro-record` skill is installed, use its capture block for the record.

Scripts: `run_01_dataImport.sh`, `run_02_qc.sh`, `run_03_integration.sh`, `run_04_celltypeAssignment.sh`, `run_05_finalAnnotation.sh`, and (if requested) `run_06_DEG.sh`, `run_07_<celltype>_GSEA.sh`, `run_08_LR_LIANA.sh`.

Rmd 02 QC can use half the memory/CPUs of the integration step (no Harmony needed).
Rmd 05 Final Annotation needs only 64G / 8 CPUs / 2h — no heavy computation.
Rmd 07 GSEA and Rmd 08 LIANA: 64G / 8 CPUs / 2–4h is ample.

---

## Step 20 — Generate summary HTML report

After all Rmds are written, also generate a standalone `{WD_NAME}_summary_report.html` in `{RESULTS_DIR}`. This is a self-contained Bootstrap HTML page (no external dependencies) that:
- Summarises the study design, QC statistics, integration results, and cluster annotation consensus table
- Describes the final Seurat object in detail: all `@meta.data` columns with types/values, assays (RNA + SCT), reductions (pca, harmony, umap.harmony, umap.unintegrated), and a quick-start R code block
- Links to each individual HTML report and to `seurat.annotated.rds` using the base URL pattern provided by the user (or ask if not known)

Ask: "Is there a web-accessible URL prefix for the results directory (e.g. https://myserver.example.org/results/{project}/)? This will be used to create clickable links in the summary report."

---

## Final submission instructions

**Scheduler adaptation.** The stage scripts in this skill are written in SLURM form. When `SCHEDULER` is not `slurm`, write each stage script with the header lines of the scheduler table above, and print the submit commands with that scheduler's submit command and the order below. For `local`, write the stage scripts without header lines, run nothing yourself, and print `bash run_01_... && bash run_02_... && ...` in stage order (stopping at the first failure); the `singularity exec` lines stay as they are. Never run R or Singularity on the login node of a cluster.


Display after all files are written:

```
Files written:
  {TODAY_YYMMDD}_{WD_NAME}_01_dataImport.Rmd
  {TODAY_YYMMDD}_{WD_NAME}_02_qc.Rmd
  {TODAY_YYMMDD}_{WD_NAME}_03_integration.Rmd
  {TODAY_YYMMDD}_{WD_NAME}_04_celltypeAssignment.Rmd
  run_01_dataImport.sh
  run_02_qc.sh
  run_03_integration.sh
  run_04_celltypeAssignment.sh

Submission order:
  sbatch {PCLI_FLAG}run_01_dataImport.sh
  # Wait for completion, then the QC gate: review QC_adaptive_thresholds.csv per sample.
  # Flag low or odd samples, say what removing flagged cells and doublets would change,
  # and wait for the user's answer. Then set APPLY_QC_FLAGS and REMOVE_DOUBLETS in Rmd 02.
  sbatch {PCLI_FLAG}run_02_qc.sh
  # Review 02_qc.html — check QC plots, verify cell counts look right
  # Then:
  sbatch {PCLI_FLAG}run_03_integration.sh
  # Only if the user chose ACT: while 03 runs, the user submits ACT_cluster_input_harmony.txt to
  #   https://www.thecellvision.org/celltype/
  #   and saves the result as ACT_Annotationresults_top10.txt in the results dir
  sbatch {PCLI_FLAG}run_04_celltypeAssignment.sh
  # Review annotation_consensus_per_cluster.xlsx
  # Fill in harmony.clusters_consensus.txt with your final cell type labels
  sbatch {PCLI_FLAG}run_05_finalAnnotation.sh
  # Review propeller_results.xlsx and the annotated UMAP. Then any requested:
  sbatch {PCLI_FLAG}run_06_DEG.sh
  sbatch {PCLI_FLAG}run_07_<celltype>_GSEA.sh
  sbatch {PCLI_FLAG}run_08_LR_LIANA.sh
```

After each job, check its log for errors before calling it successful. When all are done, make sure `{RESULTS_DIR}/RUN_INFO.txt` also records the inputs, container image, seed, QC thresholds, what was removed at the QC gate and by whose decision, annotation references, DEG design and comparisons, and any job IDs.

---

## Notes for the assistant

### Cluster-based analysis
- **Never exclude whole clusters from QC.** Only per-cell filtering is appropriate (percent.mt, nFeature, doublet score), and only after the user has approved it at the QC gate. The cluster QC plots in Rmd 02 are for informational review only.
- **BAD_CLUSTERS parameter is banned** from the pipeline. Remove it entirely.

### Gene naming
- Pre-existing Seurat RDS files from CellRanger often use Ensembl IDs (e.g. `ENSMUSG00000019987`) as gene names, not symbols. This causes: (a) `PercentageFeatureSet(pattern = "^mt-")` to return 0 for all cells, (b) SingleR, scType, ACT, and Azimuth to fail silently or return no matches.
- Always check gene names after loading the first RDS. If they look like Ensembl IDs, add the conversion step (see Step 11). The `features.tsv.gz` from any sample's CellRanger output contains the Ensembl→symbol mapping.
- Use `make.unique()` after mapping to handle duplicate gene symbols (common with mitochondrial or pseudogenes).

### Data integrity before integration
- After loading `qc_rds/`, always print and verify the number of samples matches the expected count. Stale files from previous pipeline attempts (e.g. `SeuratProject.seurat.rds` from a pool-level combined object) can be inadvertently picked up by `list.files()`, inflating the cell count by 2–3× and causing all downstream failures. This is easier to catch early than to diagnose from a failed Harmony run.

### Harmony integration
- Use `RunHarmony(obj, group.by.vars = "orig.ident", reduction = "pca", reduction.save = "harmony", verbose = FALSE)` directly.
- Do NOT use `IntegrateLayers(method = HarmonyIntegration, ...)` — it calls `harmony::HarmonyMatrix` internally which is not exported in harmony >= 1.0.
- Do NOT pass `assay.use =` to `RunHarmony` — removed in harmony v1.2+. Harmony operates on the PCA embedding directly.
- Do NOT call `JoinLayers(assay = "SCT")` — `SCTAssay` is a v4-style class that does not support `JoinLayers`.
- Before calling `RunHarmony`, print `nrow(Embeddings(obj, "pca"))` vs `ncol(obj)` to verify they match. If they don't, the root cause is always a data integrity problem (wrong files loaded, wrong object), not an API issue.

### SeuratObject v5 API
- `slot=` argument is removed everywhere → use `layer=`.
- `CellCycleScoring` calls defunct `slot=` internally. Use manual `GetAssayData(layer = "data")` + `colMeans` approach.
- `as.SingleCellExperiment()` and `DietSeurat()` call defunct `PackageCheck()`. Build SCE directly from counts matrix.
- `JoinLayers(assay = "RNA")` is needed before `NormalizeData`, `FindAllMarkers`, and `FindMarkers`.
- Seurat plotting functions (`DimPlot`, `VlnPlot`, `FeaturePlot`) work correctly in the r4_6_0 container — use them normally.

### SCTransform on split layers
- `split(RNA, f = orig.ident)` → `SCTransform` → `RunPCA` is the correct Seurat v5 pattern for Harmony. Do this in the integration Rmd (not the QC Rmd).
- The resulting SCT assay stores scale.data correctly for all cells as an `SCTAssay` object.
- The rough clustering in Rmd 02 QC can also use this pattern, or use standard `NormalizeData` → `ScaleData` — either works for the QC step.

### ACT file format
- ACT is an external service and the file holds marker genes from the user's data: write it only if the user answered yes in Step 7, and let the user do the upload.
- The ACT online tool (https://www.thecellvision.org/celltype/) expects: one line per cluster, format `cluster_X: gene1, gene2, gene3, ...` Up to 200 genes per cluster, sorted by significance. This is NOT a tabular format.
- Always use `ungroup()` before `select()` in dplyr chains that had a `group_by()` — otherwise the grouping variable persists as an extra column in the output.
- When submitting to ACT, select the relevant tissue (e.g. "Colon" for colorectal data) and the correct species.

### Annotation references
- For datasets with **mixed immune + epithelial/stromal populations**, always run two SingleR references: one immune-focused (ImmGen / HPCA) and one broad (MouseRNAseqData / BlueprintEncode). ImmGen alone will force-assign epithelial clusters to the nearest immune label.
- scType tissue should be organ-level (e.g. "Intestine", "Lung") not species-level ("Mouse") — the organ context dramatically improves epithelial and stromal cell type resolution.
- Azimuth `pbmcref` is appropriate for immune cells but cannot annotate epithelial, fibroblast, or endothelial populations — set user expectation accordingly.
- Consensus labels from automated tools are always provisional — manual validation against canonical marker genes is required before publication.

### Azimuth gene name corruption
- `RunAzimuth` permanently overwrites the RNA assay `rownames` by converting species-specific gene symbols to human symbols (e.g. mouse `Ptprc` → human `PTPRC`). This happens in-place and cannot be undone without reloading.
- Consequence: `seurat.annotated.rds` (saved after Azimuth) has human gene names. Any code that calls `DotPlot`, `FeaturePlot`, `FindMarkers`, or `GetAssayData` by gene name will fail or silently return nothing if run on `seurat.annotated.rds` with original (mouse) gene lists.
- Always load `seurat.integrated.harmony.rds` (pre-Azimuth) for gene expression visualisation and marker analysis. Use `seurat.annotated.rds` only for metadata (cell type labels, Azimuth predictions, SingleR labels) and UMAP coordinates.
- In Rmd 05 Final Annotation: always load `seurat.integrated.harmony.rds`, not `seurat.annotated.rds`.
- When building DotPlot from `all.markers.rds`: always filter features to `marker_genes[marker_genes %in% rownames(seurat)]` before passing to `DotPlot()` — genes removed by the gene-level QC filter in Rmd 02 will cause an abort otherwise.

### Checkpoints
- Add two checkpoints in the integration Rmd:
  1. After SCTransform + RunPCA (most expensive step: ~30–60 min on 50k cells). It carries a fingerprint of the raw counts, each cell's sample and the settings (Step 13 item 2); comparing only the cell count is not enough, because a different filter can keep the same number of cells.
  2. After FindAllMarkers (can take 30–90 min). This allows tweaking ACT format or gene count thresholds without re-running the marker test. It is valid only for the clusters and test settings it was computed from, so it carries a fingerprint of both and is recomputed when they change (Step 13 item 6). Comparing only the set of cluster names is not enough: a new resolution or new filters can give the same names with different cells.
- Document in each checkpoint how to force a re-run (delete the `.rds` file).

### Differential abundance (propeller)
- **`speckle` is NOT in the image** — do not call `speckle::propeller()`. Use the manual limma reimplementation (arcsine-sqrt + `eBayes(trend=TRUE, robust=TRUE)`); `limma` is installed.
- Use `as.character()` on the metadata columns before `table()` — subsetting to a CellPop leaves phantom factor levels that break the design matrix.
- Run **per sorted CellPop separately** (proportions are compositional within a fraction).
- The function returns the columns `celltype, prop_ref, prop_test, prop_ratio, t_stat, P.Value, FDR` itself — use `log2(prop_ratio)` (test/ref) for volcano x-axes.
- One call compares two groups: run it once per `c(test, ref)` pair; with 3+ groups it never silently tests only one.

### Pseudobulk DE (edgeR)
- Sum the counts per sample with the matrix product in Step 16, not `AggregateExpression` (it renames sample IDs).
- `round()` the aggregated matrix. State in the methods whether the counts are CellBender-corrected (`{CELLBENDER}` yes) or not ambient-corrected (no).
- Only the two groups of each comparison enter each model.
- Require ≥10 cells/sample for a cell type; skip the cell type if <4 samples (or <2/group) survive.
- edgeR quasi-likelihood: `filterByExpr`, `normLibSizes`, `glmQLFit(robust = TRUE)` with no separate `estimateDisp`, `glmQLFTest`. No fold-change shrinkage.
- Keep the `stat` column in output CSVs — it is the correct GSEA ranking metric.

### GSEA (clusterProfiler / fgsea)
- `msigdbr` (26.1.0 when last checked), `clusterProfiler`, `enrichplot` are in the image (verified). `msigdbr` downloads the gene sets at runtime into `~/.cache/R/msigdbr`, so the first GSEA render needs internet on the compute node. Packages are added by rebuilding the image, never by a runtime `install.packages()`.
- **The collection(s) to test are a per-project choice driven by biology** — always ask (Step 8), never hardcode Hallmark/C7/GO:BP.
- **msigdbr 26.x API:** use `collection=` / `subcollection=` — `category=` / `subcategory=` are deprecated and will error. Columns are `gs_name` / `gene_symbol` / `gs_collection`.
- **Mouse:** use `db_species = "HS", species = "Mus musculus"` — the mouse-native DB (`db_species = "MM"`) is NOT installed; msigdbr ortholog-maps human → mouse symbols automatically.
- Rank genes by the `stat` column (signed root F from edgeR), not log2FC.
- Do not set `nPerm` — `GSEA()` uses `method = "multilevel"` (fgsea) by default, which ignores it and is more accurate than the obsolete fixed-permutation `nPerm=1000` approach.
- `gseaplot2` needs `fig.width >= 14` or the p-value table is cropped.

### LIANA ligand-receptor
- v0.1.14 requires a Seurat v3 `Assay`. `as(obj[["RNA"]], "Assay")` fails on v5 split-layer objects ("subscript out of bounds"). Rebuild: `JoinLayers` → `options(Seurat.object.assay.version="v3")` → `CreateSeuratObject(counts = GetAssayData(...,layer="counts"), meta.data=...)` → `NormalizeData`.
- Run on the full integrated object, filter results to senders/receivers afterward — never subset first.
- Use `"MouseConsensus"` resource for mouse (native symbols). The ligand column is `source_genesymbol`.
- Lower `aggregate_rank` = higher-confidence interaction (more methods agree).

### Figure conventions (recurring user preferences)
- x-axis labels: `theme(axis.text.x = element_text(angle = 45, hjust = 1))`.
- Variable-size dot plots: always add `guides(size = guide_legend(override.aes = list(...)))` or the legend collapses to a single dot size.
- Prefer `facet_wrap(~ var, nrow = 1)` over vertically stacked `facet_grid` for compactness; scale figure height to the tallest facet, not the sum.

### Deliverables (Word / PowerPoint / methods)
- `pandoc` 3.9 is in the container: `pandoc methods.md --to docx -o methods.docx` and `pandoc slides.md --to pptx -o slides.pptx` (`##` headings become slides; `::: notes :::` blocks become speaker notes). `--resource-path={CWD}` so embedded image paths resolve.
- `officer` (R) and `python-pptx` are NOT in the image — use pandoc, not those.
- Export ggplot figures to PNG (`ggsave(..., dpi = 300, bg = "white")`) for slide assembly rather than embedding HTML.
- Tool versions for methods text: Cell Ranger in `pipeline_info/nf_core_scrnaseq_software_mqc_versions.yml`; CellBender only in `cellrangermulti/*/cellbender_removebackground/*.log`.

### SLURM
- If `QUEUE_ON_CLI=yes`, always submit with `sbatch -p {QUEUE} script.sh` (the header alone is ignored on that cluster); otherwise plain `sbatch script.sh`.
- Never run R, Singularity, or heavy computation on the login node.
- Load Singularity with the configured `SINGULARITY_LOAD` line.

### General
- R line continuation: never use `\` — R expressions continue when a line ends with an open operator (`+`, `,`, `|>`, `(`). Keep `if/else` on one line.
- `set.seed(42)` immediately before every `RunUMAP`, `RunHarmony`, `scDblFinder` and `GSEA` call.
- Always pass `dims` (1:30) to `FindNeighbors` and `RunUMAP` — their defaults are 10 dimensions and none.
- FindAllMarkers: always `DefaultAssay = "RNA"` with `JoinLayers` first.
- Raw CellRanger / h5ad files are read-only. Write all outputs to `{RESULTS_DIR}`.
- **Never remove cells (low quality, doublets) or send data to an outside service without the user's answer** — the QC gate (Step 11) and the ACT question (Step 7) exist for that.
- Always install packages in the Docker image — never suggest `install.packages()` at runtime.
- `gh` CLI is not available on this cluster.
