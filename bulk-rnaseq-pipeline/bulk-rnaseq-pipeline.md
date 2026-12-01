# Bulk RNAseq Downstream Analysis Skill (tximport / DESeq2 / edgeR / HPC)

You are helping the user run **bulk RNA-seq downstream analysis** on an HPC cluster using SLURM and Singularity, starting from **nf-core/rnaseq `star_salmon` output** (`quant.sf` files). The container is `{BULK_IMAGE}` (default `docker://yannvrb56/bulkrnaseq:latest`; Dockerfile in the skills repo under `containers/bulkrnaseq/`), stored as a SIF at `{SIF}` = `{SIF_DIR}/bulkrnaseq_latest.sif`. Generate R Markdown files (one per processing stage) and a SLURM submission script for each. Walk through the steps below in order. Perform all automated steps (file scans, mode detection, QC parsing) silently before presenting results.

**This pipeline supports two library types and the difference between them is the single most error-prone part of the workflow — get the mode right before generating anything:**

| | Paired-end (standard mRNA) | 3′ DGE (3' tag) |
|---|---|---|
| Length normalisation | **Yes** — transcript length matters | **No** — 3' tag count is length-independent |
| Expression units | **TPM** (`txi$abundance`) → `l2tpm` | **CPM** (edgeR `cpm()`) → `l2cpm` |
| DESeq2 construction | `DESeqDataSetFromTximport(txi, ...)` (uses length offset) | `DESeqDataSetFromMatrix(countData = round(txi$counts), ...)` (no offset) |
| edgeR used? | No | Yes (`DGEList` → `cpm`) |

**Violating this distinction silently corrupts every downstream result.** A 3′ DGE dataset analysed with length-aware tximport offsets will produce wrong fold changes; a paired-end dataset analysed as CPM-only loses the length correction. See the **Notes for the assistant → Library mode** section.

---

## Site configuration (read first)

Before Step 0, read `~/.claude/bioinfo-skills.conf` with `cat` (plain `KEY=value` lines; template: `bioinfo-skills.conf.example` in the skills repo). Do not `source` it. Keys used by this skill:

- `QUEUE` — queue (SLURM partition); empty = omit
- `QUEUE_ON_CLI` — `yes` = also pass the queue option on the submit command (some clusters ignore the queue line in the script header)
- `SINGULARITY_LOAD` — `;`-separated shell statements that make Singularity/Apptainer available
- `SIF_DIR` — where `.sif` images live
- `BULK_IMAGE` — Docker URI of the bulk RNA-seq image (default `docker://yannvrb56/bulkrnaseq:latest`)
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

## Step 2 — Verify / pull Singularity image

```bash
ls {SIF} 2>/dev/null
```

- **Found**: verify it has the required packages (run silently inside the SIF):
  ```bash
  {SINGULARITY_LOAD}
  singularity exec {SIF} \
    Rscript -e 'for (p in c("tximport","DESeq2","edgeR","apeglm","fgsea","msigdbr","GseaVis","DRIMSeq","DEXSeq","stageR","openxlsx","tidyverse","matrixStats","ggrepel","showtext","ComplexHeatmap","plotly","DT")) cat(sprintf("%-12s %s\n", p, requireNamespace(p, quietly=TRUE)))'
  ```
  `tximport`, `DESeq2`, `edgeR`, `apeglm`, `fgsea` are mandatory. `msigdbr` is needed only if GSEA is requested; `GseaVis` only for `gseaNb` enrichment curves; `DRIMSeq`, `DEXSeq` and `stageR` only if the DTU module is requested; `showtext` only for unicode-label PCA figures; `ComplexHeatmap` only for the heatmap module; `plotly` and `DT` only for the consolidated client report. (`rtracklayer` is no longer required — annotation is staged as TSVs, not parsed from the GTF in R.) If a mandatory one is `FALSE`, stop and tell the user the image must be rebuilt (packages go in the Docker image, never `install.packages()` at runtime).
- **Not found**: tell the user to pull it on a compute node first (not the login node):
  ```bash
  cd {SIF_DIR}
  singularity pull bulkrnaseq_latest.sif {BULK_IMAGE}
  ```

---

## Step 3 — Detect input data structure

**Auto-detect silently** — find the nf-core/rnaseq salmon quantifications and the multiqc stats:

```bash
# Per-sample salmon quantifications (the import unit)
find {CWD} -maxdepth 8 -name "quant.sf" 2>/dev/null | head -40

# nf-core multiqc general stats (for QC join + mode detection)
find {CWD} -maxdepth 8 -path "*multiqc*star_salmon*" -name "multiqc_general_stats.txt" 2>/dev/null | head -3

# nf-core's own tx2gene (PREFERRED annotation source — exact match to quant.sf)
find {CWD} -maxdepth 8 -name "salmon.merged.tx2gene.tsv" 2>/dev/null | grep "star_salmon" | head -3

# Reference GTF (only needed for gene_biotype, which the tx2gene.tsv lacks)
find {CWD} /Genomes -maxdepth 4 -name "*.gtf" 2>/dev/null | head -10
```

Each `quant.sf` lives in a sample folder (`.../star_salmon/<SAMPLE>/quant.sf`). The parent folder name is the sample id. Tell the user how many quantified samples were found and where. If no `quant.sf` is found, stop — this pipeline starts from nf-core/rnaseq `star_salmon` output.

Store the multiqc stats path as `{MULTIQC_STATS}` and the salmon base dir as `{SALMON_DIR}`.

---

## Step 4 — Detect library mode (paired-end vs 3′ DGE) and confirm

**Auto-detect silently** from `{MULTIQC_STATS}`:

```bash
# Paired-end signals: "Read 1"/"Read 2" sub-rows, non-zero properly_paired, ISR/ISF library type
grep -E " Read [12]\t| Read [12]$" {MULTIQC_STATS} | head -2   # present => paired-end
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i ~ /properly_paired_percent/)pp=i; if($i ~ /salmon-library_types/)lt=i}} NR>1 && $1 !~ /Read [12]$/{print $1"\t"$pp"\t"$lt; if(NR>4)exit}' {MULTIQC_STATS}
```

**Decision rule:** `Read 2` rows present OR `properly_paired_percent > 0` → **paired-end**. Otherwise (single-end, library type `SR`/`U`, properly_paired empty/0) → **3′ DGE**.

Present the inferred mode and the evidence, then **ask the user to confirm**:
"Detected **{MODE}** (evidence: …). Is that correct? [paired-end / 3pDGE]"

Store as `{MODE}` ∈ {`paired-end`, `3pDGE`}. This drives Step 11 (import), Step 12 (DESeq2 construction), and whether the DTU module (Step 8 item 5 / Step 13b) is available — **DTU is disabled for `3pDGE`** (see Step 8).

---

## Step 5 — Organism & annotation

Ask: "What organism / genome build?" (mouse `mm39`, human `GRCh38`, etc.) → store `{ORGANISM}`.

**Salmon `quant.sf` quantifies at the transcript level — `tx2gene` is required for gene-level summarisation; do not skip it.** Two pieces of annotation are needed:

1. **`tx2gene` (transcript_id → gene_id):** **prefer nf-core's own `star_salmon/salmon.merged.tx2gene.tsv`** (detected in Step 3) over re-parsing the GTF. It is exact-matched to the quantified transcripts (no transcript-version mismatch) and reads in milliseconds. Stage it: `cp .../star_salmon/salmon.merged.tx2gene.tsv {CWD}/ref/tx2gene.tsv`. Columns: `transcript_id, gene_id, gene_name` (header present); tximport uses the first two.
2. **`gene2typesym` (gene_id → gene_biotype, gene_name):** the nf-core tx2gene **lacks `gene_biotype`**, which the `protein_coding` filter needs — so derive it from the GTF. **Do NOT `rtracklayer::import` the GTF** (a full mouse/human GTF is multi-GB and risks OOM in a 32 G job). Extract it with a streaming awk pass over **transcript lines** (filtered nf-core GTFs have **no top-level `gene` feature lines** — keying on `$3=="gene"` silently yields an empty map):
   ```bash
   awk -F'\t' '$3=="transcript"{
     gid=gbt=gnm="";
     if (match($9,/gene_id "[^"]+"/))      gid=substr($9,RSTART+9, RLENGTH-10);
     if (match($9,/gene_biotype "[^"]+"/)) gbt=substr($9,RSTART+14,RLENGTH-15);
     if (match($9,/gene_name "[^"]+"/))    gnm=substr($9,RSTART+11,RLENGTH-12);
     if(!(gid in s)){s[gid]=1; print gid"\t"gbt"\t"gnm}
   }' {GTF_PATH} > {CWD}/ref/gene2typesym.tsv   # no header: gene_id, gene_biotype, gene_name
   ```
   Verify it is non-empty and has a sane biotype spread (`cut -f2 ref/gene2typesym.tsv | sort | uniq -c`) — expect ~20k `protein_coding` for mouse/human.

Store `{TX2GENE_TSV}` and `{GENE2TYPESYM_TSV}`. The GTF copy under nf-core `work/` is transient — stage the two small TSVs into `{CWD}/ref/` so the Rmd does not depend on `work/`. If no GTF is reachable at all, fall back to building both from the GTF, or proceed without the `gene_biotype` filter (warn the user that protein-coding filtering will be skipped).

---

## Step 6 — Sample sheet (auto-scaffold + metadata)

**Auto-generate a samples scaffold** from the detected `quant.sf` folders and the QC join, then have the user fill in experimental factors.

1. Build a draft `{WD_NAME}_samples.xlsx` with one row per detected sample:
   - `Sample` — the sample folder name (must match the multiqc `Sample` column exactly)
   - `Folder` — relative path to the folder containing `quant.sf`
   - `Condition` — **blank, user fills in** (the primary DE factor)
   - `Include` — `Yes` by default; `No` drops the sample from differential expression and every later stage
   - `ExcludeReason` — blank; required when `Include` is `No` (what the QC showed)
   - plus the curated QC columns from Step 7, pre-joined
2. Show the table. Ask the user to fill `Condition` (and any extra factors: `Cell`, `Experiment`, `Genotype`, `Sex`, `Batch`, etc.; continuous covariates such as age or RIN stay numeric).
3. Validate: `Condition` values cannot contain spaces; `Include` is `Yes` or `No`; every `No` has an `ExcludeReason`; warn if the included samples have only one condition (no DE possible) or fewer than 2 replicates per condition (DE underpowered).

**Never set `Include` to `No` yourself.** Flag the sample, show the evidence, and wait for the user's decision.

Store as `{SAMPLE_META}`. If the user already has a hand-made samples xlsx (as in the example Rmds), offer to use that instead and just join QC onto it (a sheet without `Include` means every sample is included).

---

## Step 7 — QC metric join (curated)

Parse `{MULTIQC_STATS}` and join a **curated subset** of QC metrics onto `samples` (keyed on `Sample`), so they are available for colouring exploratory PCA. **Filter out the per-read sub-rows first** (`Sample` ending in ` Read 1` / ` Read 2`) — they have mostly empty columns and will corrupt the join.

Curated columns (rename to short, plottable names):

| multiqc column | samples column |
|---|---|
| `salmon-percent_mapped` | `PctMapped` |
| `star-uniquely_mapped_percent` | `UniqMapPct` |
| `picard_mark_duplicates-PERCENT_DUPLICATION` | `PctDup` |
| `sortmerna-rRNA_pct` | `rRNApct` |
| `qualimap_rnaseq-5_3_bias` | `Bias5to3` |
| `qualimap_rnaseq-reads_aligned` | `ReadsAligned` |

R snippet (goes in Rmd 01):
```r
qc <- read.delim("{MULTIQC_STATS}", check.names = FALSE)
qc <- qc[!grepl(" Read [12]$", qc$Sample), ]          # drop per-read sub-rows
qc <- qc %>% dplyr::transmute(
  Sample       = Sample,
  PctMapped    = `salmon-percent_mapped`,
  UniqMapPct   = `star-uniquely_mapped_percent`,
  PctDup       = `picard_mark_duplicates-PERCENT_DUPLICATION`,
  rRNApct      = `sortmerna-rRNA_pct`,
  Bias5to3     = `qualimap_rnaseq-5_3_bias`,
  ReadsAligned = `qualimap_rnaseq-reads_aligned`)
samples <- dplyr::left_join(samples, qc, by = "Sample")
stopifnot(!any(is.na(samples$PctMapped)))             # catches Sample-name mismatches early
```
The `stopifnot` is important: if the join key doesn't match (e.g. the samples `Sample` differs from the multiqc `Sample`), every QC column becomes `NA` silently. Fail loudly instead. Some nf-core columns are occasionally absent depending on the run — guard each `select` with `any(colnames(qc) == ...)` and drop missing ones with a warning rather than erroring.

These columns become PCA colour overlays in Step 11: `plotPCA(vsd, intgroup = "PctMapped")`, `"PctDup"`, `"rRNApct"`, etc. — a fast way to spot a PC driven by a technical artefact rather than biology.

---

## Step 8 — DE comparisons & downstream menu

Ask: "Which condition is the reference (baseline) level?" and "Which contrasts do you want?", each as test vs baseline (e.g. each treatment vs reference; the baseline may also be a non-reference level, such as B vs C). For multi-factor designs, ask for the design formula (default `~ Condition`), with the factor of interest last. Store as `{REF}`, `{DESIGN}` and `{CONTRASTS}`.

Ask which optional downstream modules to generate (multi-select):
1. **GSEA** — in-R `fgsea`, ranked by the DESeq2 Wald statistic (`stat`). Ask which **MSigDB collection(s)** to test (per-project biology choice; same menu as the seurat skill: H / C2:CP / C5 GO:BP / C7:IMMUNESIGDB / C8 / C6 / C3:TFT). Store as `{GSEA_COLLECTIONS}`.
2. **GseaVis enrichment plots** — `gseaNb` curves for named gene sets of interest.
3. **Counts-of-interest plots** — `plotCounts` jitter plots for a user-supplied gene list (e.g. sex genes `Xist`/`Ddx3y` for sex-check, or pathway genes). Store as `{GOI}`.
4. **Heatmap** — `ComplexHeatmap` of top variable / top DE genes. Ask which of the two.
5. **Differential transcript usage (DTU)** — isoform-proportion changes between conditions from the same `quant.sf` files (no new upstream run): DRIMSeq filter → DEXSeq → stageR. **Paired-end only: if `{MODE}` = `3pDGE`, do not offer this item** — a 3′ tag library carries no isoform-level information and the results would be meaningless; say so if the user asks. Ask for: the single contrast to test (DEXSeq runs one contrast at a time; default = the first contrast from above; more can be added as extra runs), and filter thresholds (defaults: `min_samps_gene_expr` = n samples, `min_gene_expr` = 10, `min_samps_feature_expr` = smallest condition size, `min_feature_expr` = 10, `min_samps_feature_prop` = smallest condition size, `min_feature_prop` = 0.1). Store as `{DTU_CONTRAST}` and `{DTU_FILTERS}`.

`msigdbr` + `fgsea` must be in the image for module 1; `GseaVis` for module 2; `DRIMSeq` + `DEXSeq` + `stageR` for module 5 (verified in Step 2).

---

## Step 9 — SLURM resources

Bulk RNAseq is light compared with scRNA. Defaults:
1. Standard (≤ 24 samples) — 32G, 2h, 4 CPUs
2. Large (> 24 samples, or many contrasts/GSEA collections, or the DTU module) — 64G, 4h, 8 CPUs (DEXSeq on transcript-level counts is the slowest step; use this tier for `run_04_dtu.sh` regardless of sample count)
3. Custom

Never run R or Singularity on the login node.

---

## Step 10 — Project name / author

Ask for author name and project title for the Rmd headers.

---

## Step 11 — Generate Rmd 01: Import, Annotation & QC

Write `{TODAY_YYMMDD}_{WD_NAME}_01_import_qc.Rmd`. **Self-contained — do NOT `source('Rcode/*.R')`; inline every function used.** Set `options(scipen = 9)`.

**Every stage Rmd (01–04 and the report)** starts its setup chunk with `SEED <- 42; set.seed(SEED)` and ends with this chunk (`{NN}` = stage number, or `report`):
```r
si <- sessionInfo()
writeLines(capture.output(si), file.path(OUT, "{WD_NAME}_{NN}_sessionInfo.txt"))
si
```

Key sections:
1. **Load libraries** (mode-dependent): always `tximport, DESeq2, tidyverse, matrixStats, openxlsx, ggrepel`; add `edgeR` only for 3′ DGE.
2. **Load annotation** by reading the two staged TSVs (Step 5) — `tx2gene` from nf-core's `salmon.merged.tx2gene.tsv`, `gene2typesym` from the awk-extracted biotype map. Do NOT `rtracklayer::import` the GTF in the Rmd:
   ```r
   tx2gene <- read.delim(TX2GENE_TSV, header = TRUE) %>%
     dplyr::select(transcript_id, gene_id) %>% distinct() %>% filter(!is.na(transcript_id))
   gene2typesym <- read.delim(GENE2TYPESYM_TSV, header = FALSE,
     col.names = c("gene_id","gene_biotype","gene_name")) %>% distinct()
   ```
3. **Import samples + QC join** (Steps 6–7).
4. **tximport — MODE-BRANCHED (the critical fork):**
   ```r
   files <- file.path(dir, samples$Folder, "quant.sf")
   names(files) <- samples$Sample
   stopifnot(all(file.exists(files)))
   txi_all <- tximport(files, type = "salmon", tx2gene = tx2gene)

   # Include / ExcludeReason (Step 6): QC plots keep every sample; everything downstream uses included ones
   if (!"Include" %in% names(samples)) samples$Include <- "Yes"
   if (!"ExcludeReason" %in% names(samples)) samples$ExcludeReason <- NA_character_
   stopifnot(all(samples$Include %in% c("Yes", "No")))
   keep <- samples$Include == "Yes"
   reason <- samples$ExcludeReason[!keep]
   stopifnot(all(!is.na(reason) & nzchar(trimws(reason))))     # every exclusion needs a reason
   samples_all <- samples
   samples <- samples[keep, , drop = FALSE]
   txi <- txi_all
   for (m in c("abundance", "counts", "length")) txi[[m]] <- txi_all[[m]][, keep, drop = FALSE]
   if (any(!keep)) knitr::kable(samples_all[!keep, c("Sample", "ExcludeReason")], caption = "Excluded samples")

   intCt <- round(txi$counts, 0)                 # ALWAYS round: quant.sf counts are not integers
   colnames(intCt) <- paste0(colnames(intCt), ".intCt")
   ```
   Then, **paired-end**:
   ```r
   l2tpm <- log2(txi$abundance + 1)              # TPM = length-normalised
   colnames(l2tpm) <- paste0(colnames(l2tpm), ".l2tpm")
   dumpDat <- merge(intCt, l2tpm, by = 0, all = TRUE)
   ```
   or **3′ DGE**:
   ```r
   y     <- edgeR::DGEList(txi$counts)           # NO length normalisation for 3' tag data
   cpms  <- edgeR::cpm(y)
   l2cpm <- log2(cpms + 1)
   colnames(l2cpm) <- paste0(colnames(l2cpm), ".l2cpm")
   dumpDat <- merge(intCt, l2cpm, by = 0, all = TRUE)
   ```
   Use the expression suffix (`.l2tpm` vs `.l2cpm`) consistently everywhere downstream.
5. **Annotate** `dumpDat` → `assembleDat`: name the gene-ID column `gene_id` (`merge(by = 0)` calls it `Row.names`); merge `gene2typesym`; add `Avg = rowMeans(.l2tpm/.l2cpm)`, `Var = rowVars(...)`, `LowExpLowVar = (Avg <= 0.1 & Var <= 0.1)`.
6. **MPG (max-per-gene representative)** — loop over unique `gene_name`, mark the highest-`Avg` geneid `"Yes"` (first on ties). Used to deduplicate symbols for plotting/ranking.
7. **QC boxplots** — all genes, then expressed protein-coding only (`MPG == "Yes" & gene_biotype == "protein_coding" & LowExpLowVar == "No"`).
8. **Exploratory PCA** — on **all** samples: build `dds_qc` from `txi_all` / `samples_all` with the mode's constructor (Step 12) and `design = ~ 1`, then `vsd <- vst(dds_qc, blind = TRUE)`, `plotPCA(vsd, intgroup = "Condition", ntop = 500)`, plus one PCA per curated QC column (`PctMapped`, `PctDup`, `rRNApct`, `Bias5to3`, …) to catch technical drivers, one per extra design factor, and one by `Include` if any sample is excluded. **Lay the panel out compactly** — put the `dds_qc`/`vst` build in its own chunk, then a plotting chunk with `fig.width=7, fig.height=6, out.width="50%", fig.show="hold"` so the PCAs tile 2-per-row (larger panels, still compact) instead of stacking full-height with whitespace between them. `print()` each plot (including the first) inside the loop so `fig.show="hold"` collects them all. (Tune density via `out.width`: `"50%"` = 2/row, `"33%"` = 3/row smaller.)
9. Save a checkpoint: `saveRDS(list(txi = txi, samples = samples, assembleDat = assembleDat), file.path(OUT, "import_checkpoint.rds"))` and write `assembleDat` to xlsx.

---

## Step 12 — Generate Rmd 02: Differential Expression

Write `{TODAY_YYMMDD}_{WD_NAME}_02_deg.Rmd`. Load the checkpoint from Rmd 01.

Key sections:
1. **Constants and factors** (define the constants once, at the top):
   ```r
   DESIGN    <- {DESIGN}                      # e.g. ~ Condition, or ~ Batch + Condition
   FACTOR    <- "Condition"                   # factor the contrasts test; last term of DESIGN
   LEVELS    <- c("{REF}", {OTHER_LEVELS})    # every level: reference first, then the order to plot
   CONTRASTS <- list(c("{TEST}", "{REF}"))    # one c(test, baseline) per contrast
   PADJ_SIG  <- 0.05
   LFC_SIG   <- 1

   samples[[FACTOR]] <- factor(samples[[FACTOR]], levels = LEVELS)
   for (v in all.vars(DESIGN)) if (is.character(samples[[v]]) || is.logical(samples[[v]])) samples[[v]] <- factor(samples[[v]])
   samples <- droplevels(samples)
   rownames(samples) <- samples$Sample
   ```
   A categorical covariate coded as numbers (Batch 1/2/3) needs an explicit `factor()`. Continuous covariates (age, RIN) stay numeric; centre and scale them with `as.numeric(scale(x))`. A value missing from `LEVELS` becomes `NA` and stops the check below. Keep the level order fixed between runs: it can move a few borderline calls.
2. **Check the design before fitting** — missing values, confounding, rank, residual degrees of freedom:
   ```r
   vars <- all.vars(DESIGN)
   stopifnot(all(vars %in% names(samples)), !anyNA(samples[, vars]))
   for (v in setdiff(vars, FACTOR))
     if (is.factor(samples[[v]])) print(table(samples[[v]], samples[[FACTOR]], dnn = c(v, FACTOR)))
   mm <- model.matrix(DESIGN, data = samples)
   if (qr(mm)$rank < ncol(mm)) stop("Design is not full rank: a term is confounded with another. See the tables above.")
   if (nrow(mm) <= ncol(mm)) stop("No residual degrees of freedom: too few samples for this design.")
   ```
   If this stops, report the confounding to the user. Do not drop a covariate without asking.
3. **Build `dds` — MODE-BRANCHED (the second critical fork):**
   - **paired-end:**
     ```r
     dds <- DESeqDataSetFromTximport(txi = txi, colData = samples, design = DESIGN)
     ```
     (passes `txi` so DESeq2 uses the average-transcript-length offset — correct for full-length libraries.)
   - **3′ DGE:**
     ```r
     dds <- DESeqDataSetFromMatrix(countData = round(txi$counts, 0), colData = samples, design = DESIGN)
     ```
     (uses the rounded integer counts directly, **no** length offset — correct for 3' tag libraries.)
4. **Fit and check the model:** `dds <- DESeq(dds)`; `resultsNames(dds)`; `plotDispEsts(dds)`. Gene-wise dispersions should scatter around a decreasing fitted curve, with final values pulled toward it. Say so in the report if the curve misses the cloud or DESeq2 reports that it replaced the parametric fit.
5. **Per-contrast results, diagnostics and apeglm shrinkage:**
   ```r
   comparisons <- character(0)
   for (ct in CONTRASTS) {
     test <- ct[1]; base <- ct[2]
     d <- dds
     if (levels(d[[FACTOR]])[1] != base) {         # apeglm needs a coefficient: refit with this baseline
       d[[FACTOR]] <- relevel(d[[FACTOR]], ref = base)
       d <- DESeq(d, quiet = TRUE)
     }
     coef <- make.names(paste0(FACTOR, "_", test, "_vs_", base))
     stopifnot(coef %in% resultsNames(d))
     res <- results(d, name = coef, alpha = PADJ_SIG)        # alpha must equal the cutoff used below
     shr <- lfcShrink(d, coef = coef, res = res, type = "apeglm")
     shr$stat <- res$stat                                     # apeglm drops the Wald statistic (GSEA ranking)

     cn <- sub(paste0("^", FACTOR, "_"), "", coef)
     cat("\n=====", cn, "=====\n")
     summary(res)                                             # up/down, Cook's outliers, independent filtering
     plotMA(res, alpha = PADJ_SIG, main = paste(cn, "(unshrunken)"))

     idx <- match(assembleDat$gene_id, rownames(shr))
     for (col in colnames(shr)) assembleDat[[paste0(cn, ".", col)]] <- shr[[col]][idx]
     comparisons <- c(comparisons, cn)
   }
   ```
   Loop over `comparisons` in every later section (never over all of `resultsNames(dds)`, which also lists covariate coefficients). In the MA plot the cloud should be centred on zero across expression levels; flag asymmetry or a trend. A truly global expression shift is re-centred by normalisation and cannot be seen here (it needs spike-ins). With an interaction term, a main-effect contrast is the effect at the other factor's reference level; test the interaction itself with its name from `resultsNames(dds)` as `coef`.
6. **Write outputs:** supplemental workbook `*_supplemental.xlsx` — a multi-sheet file bundling the per-gene `assembled` table (counts, l2tpm/l2cpm, DE stats, **plus a per-contrast `.sig` direction column** = Up/Down/ns by `LFC_SIG`/`PADJ_SIG`, **restricted to the same expressed-protein-coding-MPG universe** as the summary/volcano so all three report identical counts — genes outside that universe are `ns` by design) and the `DEG_summary` sheet (item 6b). Plus GEO processed-data matrices (`.intCt`, `.l2tpm`/`.l2cpm`) as tab-delimited txt keyed by ENSID. Keep the `.sig`/summary cutoffs identical to the volcano.
6b. **DEG summary table** — per-contrast counts of Up / Down / Total over the expressed protein-coding MPG universe. **Define `LFC_SIG` / `PADJ_SIG` once as shared constants (default `1` / `0.05`) and use them for BOTH this summary AND the volcano colouring/guides** so the table and the figure can never report different significant-gene sets. Write `*_DEG_summary.xlsx`.
   ```r
   data.frame(Comparison = cn,
              Up   = sum(lfc >  LFC_SIG & padj < PADJ_SIG),
              Down = sum(lfc < -LFC_SIG & padj < PADJ_SIG),
              Total_DE = sum(abs(lfc) > LFC_SIG & padj < PADJ_SIG))
   ```
7. **Volcano plots** — filter to expressed protein-coding MPG genes; `NA padj → 1`, `NA log2FC → 0`, ceiling small padj (`< 1e-20 → 1e-20`); inline `ggplot`, one plot per contrast. **Conventional orientation: `log2FC` on x, `-log10(padj)` on y** (the `1e-20` floor caps the y-axis at `-log10(1e-20) = 20` — this is the auto axis cap, not a hardcoded `ylim`). **Colour by direction × significance**: Up = `LFC > 1 & padj < 0.05` (red), Down = `LFC < -1 & padj < 0.05` (blue), else grey; dashed guides at `x = ±1` and `y = -log10(0.05)`:
   ```r
   d$sig <- dplyr::case_when(d[[col_lfc]] >  1 & d[[col_padj]] < 0.05 ~ "Up",
                             d[[col_lfc]] < -1 & d[[col_padj]] < 0.05 ~ "Down",
                             TRUE ~ "ns")
   # ... aes(x = LFC, y = -log10(padj), color = sig) +
   #     scale_color_manual(c(Up="red", Down="blue", ns="grey70"), breaks=c("Up","Down"))
   ```
   **Label only the top N (default 20) most significant genes per contrast — rank by `abs(.stat)` (Wald), not a LFC/padj threshold.** A fixed threshold over-labels large DEG sets (thousands pass `abs(LFC)≥1 & padj<0.05` → unreadable wall of labels + `ggrepel: N unlabeled data points (too many overlaps)`). `abs(stat)` ranks cleanly with no ties at the padj floor:
   ```r
   label_idx <- head(order(abs(d[[paste0(i, ".stat")]]), decreasing = TRUE), N_LABEL)  # N_LABEL <- 20
   d$toLabel <- NA_character_; d$toLabel[label_idx] <- d$gene_name[label_idx]
   ```
   `geom_label_repel(color = "black")` on `toLabel` only; x-limits from `max(abs(LFC))`.
8. **Write `.rnk` files** for the GSEA module: `gene_name` + Wald `stat`, MPG protein-coding only, `complete.cases`, into `{RESULTS_DIR}/gsea/`.
9. **Counts-of-interest plots** (only if requested):
   ```r
   GOI <- c({GOI})                                           # gene symbols, quoted
   hit <- assembleDat[assembleDat$gene_name %in% GOI & assembleDat$MPG == "Yes", ]
   absent <- setdiff(GOI, hit$gene_name)
   if (length(absent)) cat("Not found:", paste(absent, collapse = ", "), "\n")
   for (k in seq_len(nrow(hit))) {
     d <- plotCounts(dds, gene = hit$gene_id[k], intgroup = FACTOR, returnData = TRUE)
     print(ggplot(d, aes(x = .data[[FACTOR]], y = count)) +
       geom_jitter(width = 0.15, height = 0, size = 2) + scale_y_log10() +
       labs(title = hit$gene_name[k], x = NULL, y = "Normalised count + 0.5") + theme_bw())
   }
   ```
10. **Heatmap** (only if requested):
    ```r
    N_TOP <- 50
    vsd  <- vst(dds, blind = FALSE)
    pool <- with(assembleDat, gene_id[which(MPG == "Yes" & gene_biotype == "protein_coding" & LowExpLowVar == "No")])
    pool <- intersect(pool, rownames(vsd))
    mat  <- assay(vsd)[pool, ]
    mat  <- mat[head(order(matrixStats::rowVars(mat), decreasing = TRUE), N_TOP), ]
    mat  <- t(scale(t(mat)))                                  # row z-score
    rownames(mat) <- assembleDat$gene_name[match(rownames(mat), assembleDat$gene_id)]
    ann  <- as.data.frame(SummarizedExperiment::colData(dds)[, all.vars(DESIGN), drop = FALSE])
    ComplexHeatmap::Heatmap(mat, name = "z-score",
      top_annotation = ComplexHeatmap::HeatmapAnnotation(df = ann),
      row_names_gp = grid::gpar(fontsize = 7))
    ```
    For top DE genes, restrict `pool` to genes significant in the contrast (`padj < PADJ_SIG`, `abs(LFC) > LFC_SIG`) and rank by `abs(.stat)` in place of variance.
11. **Save the checkpoint** used by the consolidated report (`universe` = the expressed protein-coding MPG table of item 6b):
    ```r
    saveRDS(list(dds = dds, assembleDat = assembleDat, universe = universe,
                 deg_summary = deg_summary, comparisons = comparisons),
            file.path(OUT, "deg_checkpoint.rds"))
    ```

---

## Step 13 — Generate Rmd 03: GSEA (if requested)

Write `{TODAY_YYMMDD}_{WD_NAME}_03_gsea.Rmd`. **Use in-R `fgsea` — self-contained, no external Java GSEA.**

1. Build ranked vector per contrast from the DESeq2 Wald `stat` (dedup by gene, drop NA, `arrange(desc(stat))`).
2. Gene sets via `msigdbr` over `{GSEA_COLLECTIONS}`. **Mouse: `msigdbr(db_species = "HS", species = "Mus musculus", collection = ..., subcollection = ...)`** then split `gene_symbol` by `gs_name` into a named list for fgsea. (Use current API: `collection`/`subcollection`, not deprecated `category`/`subcategory`.)
   - **`C2:CP` ("canonical pathways") is NOT one subcollection — do not query `subcollection = "CP"` directly.** msigdbr splits canonical pathways across `CP`, `CP:BIOCARTA`, `CP:KEGG_LEGACY`, `CP:KEGG_MEDICUS`, `CP:PID`, `CP:REACTOME`, `CP:WIKIPATHWAYS`; an exact match on `"CP"` only returns the small generic bucket (~17 gene sets) and silently misses Reactome/KEGG/BioCarta/PID/Wiki entirely (~3,000+ sets). For "C2:CP" as commonly meant (all canonical pathways), fetch the whole collection and filter locally instead:
     ```r
     all_c2 <- msigdbr(db_species = "HS", species = "Mus musculus", collection = "C2")
     cp_sets <- all_c2[grepl("^CP", all_c2$gs_subcollection), ]   # excludes CGP (chemical/genetic perturbations)
     ```
   - **Caveat — the gene-set data are downloaded, not bundled.** `msigdbr` 24.1.0 and later fetches them at runtime (the `msigdbdf` package is no longer needed); 25.1.1 was observed to cache them in `~/.cache/R/msigdbr` and reuse them. The version in the container depends on when the image was built. The first render therefore **needs internet on the compute node** unless the cache already holds the data. Record `unique(db_version)` from the returned table in the report.
3. `set.seed(SEED)` immediately before each `fgsea(pathways = sets, stats = gene_ranks, minSize = 10, maxSize = 500)` call (its p-values come from random sampling), per collection per contrast; `padj < 0.05`.
4. NES bar/dot plots (colour by sign); leading-edge genes per significant set to xlsx (one sheet per collection).
5. If GseaVis requested: `gseaNb()` enrichment curves for named sets of interest; **`fig.width >= 14`** or the p-value table is cropped.

---

## Step 13b — Generate Rmd 04: Differential Transcript Usage (if requested; paired-end only)

Write `{TODAY_YYMMDD}_{WD_NAME}_04_dtu.Rmd`. **Self-contained**; `knitr::opts_chunk$set(cache = FALSE)`; `options(scipen = 9)`; **load `DRIMSeq`/`DEXSeq`/`stageR`/`tximport` BEFORE `tidyverse`** (namespace masking, see Notes). Load `samples` from the Rmd 01 checkpoint and `tx2gene` from `{TX2GENE_TSV}`. This module does **not** reuse the gene-level `txi` — it re-imports at transcript level. It tests one contrast, `{DTU_CONTRAST}` (subset `samples` to the two conditions involved before filtering). The checkpoint holds included samples only. The DTU model below does **not** adjust for the covariates in `{DESIGN}`; tell the user if there are any.

1. **Transcript-level import** — the key difference from Rmd 01 (`txOut = TRUE`, no `tx2gene` collapse):
   ```r
   files <- file.path(dir, samples$Folder, "quant.sf"); names(files) <- samples$Sample
   stopifnot(all(file.exists(files)))
   txi_tx <- tximport(files, type = "salmon", txOut = TRUE, countsFromAbundance = "scaledTPM")
   cts <- txi_tx$counts[rowSums(txi_tx$counts) > 0, ]
   txdf <- tx2gene[match(rownames(cts), tx2gene$transcript_id), ]
   stopifnot(!any(is.na(txdf$gene_id)))          # fail loudly on a tx2gene / quant.sf mismatch
   counts <- data.frame(gene_id = txdf$gene_id, feature_id = txdf$transcript_id, cts, check.names = FALSE)
   ```
   `scaledTPM` (not `lengthScaledTPM`) is the recommended setting for DTU: it corrects for library size but preserves within-gene length information, so proportions are not distorted by transcript length.
2. **DRIMSeq filter** (used only for filtering, not testing), thresholds from `{DTU_FILTERS}`:
   ```r
   d <- dmDSdata(counts = counts,
                 samples = data.frame(sample_id = samples$Sample, condition = samples$Condition))
   d <- dmFilter(d, min_samps_gene_expr = .., min_gene_expr = .., min_samps_feature_expr = ..,
                 min_feature_expr = .., min_samps_feature_prop = .., min_feature_prop = ..)
   ```
   Report how many genes/transcripts survive (and how many genes have ≥ 2 transcripts — single-isoform genes cannot show DTU). Stop with a clear message if almost nothing passes.
3. **DEXSeq** — transcripts as "exons", genes as groups; **round** the (non-integer) `scaledTPM` counts:
   ```r
   sample.data <- DRIMSeq::samples(d)
   count.data  <- round(as.matrix(DRIMSeq::counts(d)[, -c(1, 2)]))
   dxd <- DEXSeqDataSet(countData = count.data, sampleData = sample.data,
                        design = ~ sample + exon + condition:exon,
                        featureID = DRIMSeq::counts(d)$feature_id,
                        groupID   = DRIMSeq::counts(d)$gene_id)
   dxd <- estimateSizeFactors(dxd)
   dxd <- estimateDispersions(dxd, quiet = TRUE)
   dxd <- testForDEU(dxd, reducedModel = ~ sample + exon)
   dxr <- DEXSeqResults(dxd, independentFiltering = FALSE)   # stageR does its own filtering logic
   qval <- perGeneQValue(dxr)                                # gene-level q-values (screening stage)
   ```
   Set `BPPARAM = BiocParallel::MulticoreParam({CPUS})` on the DEXSeq calls if the job has > 1 CPU.
4. **stageR two-stage testing** — stage 1 screens genes (`qval`), stage 2 confirms which transcripts, controlling the overall FDR (OFDR) across both:
   ```r
   pConfirmation <- matrix(dxr$pvalue, ncol = 1, dimnames = list(dxr$featureID, "transcript"))
   pScreen <- qval
   tx2g <- data.frame(transcript = dxr$featureID, gene = dxr$groupID)
   stageRObj <- stageRTx(pScreen = pScreen, pConfirmation = pConfirmation,
                         pScreenAdjusted = TRUE, tx2gene = tx2g)
   stageRObj <- stageWiseAdjustment(stageRObj, method = "dtu", alpha = 0.05, allowNA = TRUE)
   padj <- getAdjustedPValues(stageRObj, order = FALSE, onlySignificantGenes = FALSE)
   ```
   Report **stageR-adjusted** gene and transcript calls (`gene` / `transcript` columns of `padj`) as the significant sets — not the raw DEXSeq per-transcript padj, which is not gene-level FDR-controlled.
5. **Summary table** — per contrast: genes tested, transcripts tested, DTU genes (stageR gene padj < 0.05), DTU transcripts (stageR transcript padj < 0.05). Add a `DTU_summary` sheet.
6. **Isoform-proportion plots** — for the top N (default 12) DTU genes ranked by stageR gene padj: mean isoform proportion (`count / gene total`, per sample, then per condition) as stacked bars or per-sample dots, one panel per gene, facetted, transcripts labelled by `transcript_id`. Join `gene_name` from `gene2typesym` for panel titles. Same compact tiling as the PCA panel (`fig.show="hold"`, `out.width`).
7. **Write outputs** into `{RESULTS_DIR}`: `*_DTU_results.xlsx` with sheets `DTU_summary`, `genes` (gene_id, gene_name, DEXSeq gene q, stageR gene padj), `transcripts` (transcript_id, gene_id, gene_name, log2fold change from `dxr`, raw p, stageR transcript padj, per-condition mean proportion). Plus a checkpoint `dtu_checkpoint.rds` (`dxr`, `padj`, filtered `counts`).

---

## Step 14 — Generate SLURM scripts

One script per Rmd. Template:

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

mkdir -p ${OUT}
{SINGULARITY_LOAD}

singularity exec \
    --bind ${CWD}:${CWD} \
    ${SIF} \
    Rscript -e "rmarkdown::render(
        '${CWD}/{RMD_FILE}',
        output_dir    = '${OUT}',
        knit_root_dir = '${CWD}'
    )"
```

In each script, save the render's exit status right after `singularity exec` (`status=$?`), append a dated section to `${OUT}/RUN_INFO.txt` (date, host, job id if there is one, container image, Rmd rendered), and end with `exit $status` so a failed render still fails the job. If a `repro-record` skill is installed, use its capture block for the record.

Scripts: `run_01_import_qc.sh`, `run_02_deg.sh`, and (if requested) `run_03_gsea.sh` and `run_04_dtu.sh`. `run_04_dtu.sh` uses the Large tier (64G / 4h / 8 CPUs) and does not depend on Rmd 02, only on the Rmd 01 checkpoint.

---

## Step 15 — Generate summary report

After the reports are rendered, write a standalone `{WD_NAME}_summary_report.html` into `{RESULTS_DIR}` — a self-contained page (inline CSS, **no external dependencies**, no R needed) that ties the deliverables together:
- Study-design block: mode (paired-end/3pDGE), samples/conditions, excluded samples with reasons, organism/annotation, design formula, contrast(s), significance cutoff.
- QC summary table (the curated multiqc metrics per sample).
- **Card links to each stage HTML** (`_01_import_qc.html`, `_02_deg.html`, `_03_gsea.html`, `_04_dtu.html`) and to the data deliverables (supplemental/DEG-summary/GSEA/DTU xlsx, GEO matrices).
- Headline results: DEG up/down counts, top GSEA programs, and (if run) DTU gene/transcript counts.

**Use relative links** (bare filenames) so the page works both over a web mount and from the local filesystem as long as it sits in `{RESULTS_DIR}` beside the reports — no need to know a web URL prefix. If the user has a web-accessible prefix (e.g. `https://myserver.example.org/results/...`; `WEB_URL_PREFIX` in the config) and wants absolute links, ask for it; otherwise default to relative. Verify every `href` target exists before finishing.

**Two report flavours — pick by audience:**
- *Summary index* (above) — a lightweight page that **links out** to the three stage HTMLs. For the analyst / internal use.
- *Consolidated client report* — **one self-contained HTML that embeds the actual results** (figures + tables from all three stages) for handing to the scientist. Build it as a separate Rmd (`{...}_report.Rmd`) that **loads the saved outputs** (`import_checkpoint.rds`, `deg_checkpoint.rds`, `*_GSEA_fgsea.xlsx`, and an ORA workbook only if one exists in `{RESULTS_DIR}` — this pipeline does not generate ORA) and re-plots — do NOT re-run DESeq. Use `echo=FALSE` globally (hide all code), narrative section intros in plain language (define "up = higher in <test>"), `output: html_document` with `toc_float`, `theme: flatly`, `df_print: kable`, `self_contained: true`. Render with a clean `output_file` like `{PROJECT}_Results_Report.html`. Verify it embeds figures as base64 with zero external `src` (truly portable single file).
  - **Interactive volcano + DEG table:** a `plotly` volcano (hover for gene name) alongside a `DT::datatable()` of the same expressed-protein-coding-MPG universe, both built from plain data frames (no `crosstalk` linkage — a linked-slider version was tried and then deliberately removed per user feedback; keep this section to a standalone plot + table). Sort the DEG table by `padj` ascending by default via DT's `order` option, and give it `extensions = "Buttons"` with `buttons = c("copy", "csv", "excel")` so the client can export exactly what they've searched/sorted to. Still a single portable HTML file (`self_contained: true` still applies; verify no external `src` as before).
  - **Interactive GSEA tables (and ORA, if that workbook exists):** replace static `kable` tables with one `DT::datatable()` per collection (GSEA) or per collection×direction (ORA), same `Buttons` export extension as the DEG table. Show **all** significant sets (`padj < 0.05`), not a fixed top-N — a hardcoded top-15/20 cap defeats the point of an interactive, searchable table when a collection like C5 GO:BP can have hundreds of hits. Header each table with a count like "N significant / M tested" for context. Rendering multiple `DT` widgets from a loop over sheet names in one chunk requires `results='asis'` and returning `htmltools::tagList(lapply(sheets, \(sh) htmltools::tagList(htmltools::h4(...), DT::datatable(...))))` as the chunk's final value — a bare `for` loop with `print(knitr::kable(...))` only ever shows the last widget.

## Final submission instructions

**Scheduler adaptation.** The stage scripts in this skill are written in SLURM form. When `SCHEDULER` is not `slurm`, write each stage script with the header lines of the scheduler table above, and print the submit commands with that scheduler's submit command and the order below. For `local`, write the stage scripts without header lines, run nothing yourself, and print `bash run_01_... && bash run_02_... && ...` in stage order (stopping at the first failure); the `singularity exec` lines stay as they are. Never run R or Singularity on the login node of a cluster.


```
Submission order:
  sbatch {PCLI_FLAG}run_01_import_qc.sh
  # Review 01_import_qc.html — check boxplots, PCA (biology vs QC overlays), sample grouping
  # Flag low or odd samples and wait for the user's go-ahead. To exclude one: set
  # Include = No and ExcludeReason in the samples sheet, then re-run run_01.
  sbatch {PCLI_FLAG}run_02_deg.sh
  # Review dispersion and MA plots, summary() output, volcano plots and *_assembled.xlsx
  sbatch {PCLI_FLAG}run_03_gsea.sh     # if requested
  sbatch {PCLI_FLAG}run_04_dtu.sh      # if requested (paired-end only; needs only the 01 checkpoint)
```

After each job, check its log for errors before calling it successful. When all are done, make sure `{RESULTS_DIR}/RUN_INFO.txt` also records the inputs, container image, seed, design formula, contrasts, cutoffs, excluded samples with reasons, MSigDB version and any job IDs.

---

## Notes for the assistant

### Library mode (paired-end vs 3′ DGE) — the central distinction
- **Decide and confirm the mode before generating any Rmd** (Step 4). It changes the import normalisation AND the DESeq2 constructor.
- **Paired-end:** `tximport` → `txi$abundance` is TPM (length-normalised). Expression = `l2tpm = log2(TPM + 1)`. DE via `DESeqDataSetFromTximport(txi, ...)`, which applies the average-transcript-length offset. This is correct because full-length library coverage scales with transcript length.
- **3′ DGE:** counts come from a single 3' tag per molecule, so count is **independent of transcript length** — length normalisation is wrong. Do **not** use TPM and do **not** pass `txi` to DESeq2. Expression = `l2cpm` via edgeR `DGEList` → `cpm`. DE via `DESeqDataSetFromMatrix(countData = round(txi$counts), ...)` on integer counts with no offset.
- The `tximport()` call itself is identical for both modes; the fork is entirely downstream (units + DESeq2 constructor + whether edgeR is used).

### Integer counts
- `quant.sf` / `txi$counts` are estimated counts and are **not integers**. DESeq2 requires integer `countData`. Always `round(txi$counts, 0)`.
- For paired-end, `DESeqDataSetFromTximport` handles this internally from `txi` (do not pre-round the object you pass it) — but the `intCt` table for the dump/GEO files still needs rounding.
- For 3′ DGE, you pass `round(txi$counts, 0)` directly as `countData`.

### tximport / annotation
- Salmon quantifies transcripts; `tx2gene` (transcript_id → gene_id) is mandatory for gene-level summarisation.
- **Prefer nf-core's `star_salmon/salmon.merged.tx2gene.tsv` for `tx2gene`** — it is exact-matched to the quantified transcripts (no transcript-version mismatch with `quant.sf`) and avoids parsing the GTF. Stage it to `{CWD}/ref/`.
- **`gene_biotype` is NOT in the nf-core tx2gene** — derive `gene2typesym` from the GTF. **Do not `rtracklayer::import` a full GTF** (multi-GB → OOM risk in a 32 G job); use the streaming awk extract in Step 5.
- **Filtered nf-core GTFs have no top-level `gene` feature lines** — extract biotype from `$3=="transcript"` lines and dedup by `gene_id`. Keying on `$3=="gene"` silently produces an empty map (the failure mode that motivated this approach).
- Stage both as small TSVs in `{CWD}/ref/`; the GTF under nf-core `work/` is transient and gets cleaned.
- The annotation may map several gene_ids to one gene_name. The **MPG** ("max-per-gene") flag selects one representative geneid per symbol (highest mean expression) so plots/rankings aren't duplicated. First-on-ties.
- `LowExpLowVar` (Avg ≤ 0.1 & Var ≤ 0.1) + `gene_biotype == "protein_coding"` + `MPG == "Yes"` is the standard "expressed, informative" filter for boxplots, volcanoes, and rnk files.

### QC join from multiqc
- Source: `multiqc/star_salmon/multiqc_report_data/multiqc_general_stats.txt` (60 columns).
- **Filter out `Sample` rows ending in ` Read 1` / ` Read 2`** before joining — they are per-read FastQC sub-rows with mostly empty columns and will pollute the merge.
- Join key is the multiqc `Sample` column = the salmon sample folder name. If `samples$Sample` differs, the join silently fills `NA`; assert non-NA (`stopifnot`) to fail loudly.
- Curated columns: `PctMapped, UniqMapPct, PctDup, rRNApct, Bias5to3, ReadsAligned`. Guard each against absence (`any(colnames(qc) == ...)`) since not every nf-core run emits all modules.
- Purpose: colour exploratory PCA by each QC metric (`plotPCA(vsd, intgroup = "PctDup")` etc.) to distinguish biological from technical PCs.

### apeglm / Wald statistic
- `lfcShrink(type = "apeglm")` needs `coef = <name from resultsNames(dds)>` (not a `contrast`). For a baseline other than the reference level, `relevel` and re-run `DESeq()` so the coefficient exists (Step 12 item 5).
- **Always pass `res = results(d, name = coef, alpha = PADJ_SIG)` to `lfcShrink`.** Without `res`, its `padj` comes from `results()` at the default `alpha = 0.1`, which tunes independent filtering to the wrong cutoff.
- apeglm output **has no `stat` column**; copy `res$stat` into it and keep it — the Wald statistic is the correct GSEA ranking metric (captures effect size + significance), not log2FC.

### GSEA
- Prefer in-R `fgsea` ranked by Wald `stat` over the external Java preranked GSEA — self-contained and reproducible inside the container.
- Collections are a **per-project biology choice** — always ask, never hardcode Hallmark.
- **msigdbr current API:** `collection=` / `subcollection=` (not `category`/`subcategory`). **Mouse:** `db_species = "HS", species = "Mus musculus"` — msigdbr ortholog-maps the human DB to mouse symbols (the mouse-native DB is typically not installed). Columns: `gs_name`, `gene_symbol`.
- **`C2:CP` spans multiple subcollections — never query `subcollection = "CP"` alone.** Canonical pathways are split into `CP`, `CP:BIOCARTA`, `CP:KEGG_LEGACY`, `CP:KEGG_MEDICUS`, `CP:PID`, `CP:REACTOME`, `CP:WIKIPATHWAYS`; an exact `"CP"` match silently returns only ~17 sets instead of the ~3,000+ across all canonical-pathway sources (observed directly: a run using exact-match `"CP"` tested 17 sets, and after fixing to `grepl("^CP", gs_subcollection)` tested 3,094 sets with a materially different significant-set count). Fetch the whole `C2` collection and filter subcollection names with a `"^CP"` prefix match instead (excludes `CGP`, which is a different category — chemical/genetic perturbations, not canonical pathways).
- **msigdbr downloads gene-set data at runtime** (24.1.0 and later), so the first GSEA render needs internet on the compute node. On an offline cluster, run the Rmd's `msigdbr()` calls once on a node with internet, with the same image and home directory, before submitting `run_03`.
- `GseaVis::gseaNb` chunks need `fig.width >= 14` or the p-value table is cropped.

### Differential transcript usage (DTU)
- **Paired-end only.** 3′ DGE libraries capture one tag per molecule near the 3′ end, so isoform proportions cannot be estimated. Never offer or generate Rmd 04 in `3pDGE` mode.
- DTU = change in a transcript's **share of its gene's expression** between conditions, independent of overall gene-level change. It answers a different question from Rmd 02 (a gene can be DTU-significant with no DE, and vice versa); do not describe it as "isoform DE".
- Uses transcript-level counts: `tximport(..., txOut = TRUE, countsFromAbundance = "scaledTPM")`, **not** the gene-level `txi` from Rmd 01. Counts are non-integer, so `round()` before `DEXSeqDataSet`.
- Pipeline: DRIMSeq `dmFilter` (filtering only) → DEXSeq `testForDEU` → `perGeneQValue` → stageR `stageWiseAdjustment(method = "dtu")`. Report the **stageR-adjusted** calls; raw per-transcript DEXSeq padj is not gene-level FDR-controlled.
- Filtering matters: without `dmFilter`, DEXSeq is slow and low-count transcripts inflate false positives. Single-isoform genes drop out automatically.
- DEXSeq is the slow step (minutes to hours with many transcripts); use the Large SLURM tier and pass `BPPARAM`.
- **IsoformSwitchAnalyzeR** (protein-domain / NMD / ORF consequence annotation of switching isoforms) is deliberately **not** in this module: it needs the transcript FASTA plus external predictors (Pfam, SignalP, CPC2, IUPred) that are usually web-based and will not work on offline compute nodes. Offer it as a separate follow-up if the user wants switch consequences.
- Packages `DRIMSeq`, `DEXSeq`, `stageR` must be in the `yannvrb56/bulkrnaseq` image (checked in Step 2); never `install.packages()` at runtime.

### Self-contained Rmds
- Do **not** `source('Rcode/data_formatting_tools.R')` etc. — those IGB helpers are not assumed present. Inline only the functions actually used (MPG loop, volcano builder). The example Rmds source them but barely call them; everything needed is standard `tximport`/`DESeq2`/`edgeR`/`ggplot`.

### Figures
- **Exploratory PCA panel**: build `dds_qc`/`vst` in one chunk, plot in a second chunk with `fig.width=7, fig.height=6, out.width="50%", fig.show="hold"` so the Condition + per-QC-metric PCAs tile 2-per-row. Stacking them at full `fig.height` leaves large vertical gaps between plots.
- Volcano: conventional orientation (`log2FC` on x, `-log10(padj)` on y); `NA padj → 1`, `NA log2FC → 0`, ceiling tiny padj (`< 1e-20 → 1e-20`, which auto-caps the y-axis at 20 — not a manual `ylim`). Colour Up=`LFC>1 & padj<0.05` red / Down=`LFC<-1 & padj<0.05` blue / ns grey, dashed guides at `±1` and `-log10(0.05)`. **Label only the top N≈20 genes by `abs(.stat)`** (Wald), never a LFC/padj threshold — thresholds over-label large DEG sets into an unreadable mass.
- Unicode labels (e.g. Δ for deletion genotypes) need `library(showtext); showtext_auto()` before `ggsave`.
- `ggsave(..., dpi = 300)` for figures destined for slides/supplements.

### SLURM / environment
- If `QUEUE_ON_CLI=yes`, always submit with `sbatch -p {QUEUE} script.sh` (the header alone is ignored on that cluster); otherwise plain `sbatch script.sh`.
- Load Singularity with the configured `SINGULARITY_LOAD` line. Never run R or Singularity on the login node.
- Packages live in the `{BULK_IMAGE}` Docker image — never `install.packages()` at runtime; rebuild the image to add packages.
- Raw `quant.sf` and nf-core outputs are read-only. Write all outputs to `{RESULTS_DIR}`.

### General
- **Namespace masking:** in any Rmd mixing Bioconductor + tidyverse, **load `DESeq2`/Bioc BEFORE `tidyverse`** so dplyr verbs win. `S4Vectors` exports `rename`/`first`/`setdiff`/`union`/`intersect`; loading it after dplyr shadows `dplyr::rename` and a bare `rename(new = old)` then errors with `object 'old' not found`. (The stage Rmds load tidyverse first but only call `dplyr::`-prefixed verbs; the consolidated report calls bare verbs, so order matters there.)
- **Set `knitr::opts_chunk$set(cache = FALSE)`** in every generated Rmd. These Rmds mutate a shared `assembleDat` across chunks (DE merge → `.sig` annotation → supplemental write); with `cache = TRUE`, knitr serves a stale cached copy and downstream sheets silently disagree with the live data (observed: `.sig` counts not matching the DEG summary until the cache was cleared). The pipeline is fast (tximport/DESeq are seconds) so caching buys nothing here. If a cached Rmd ever shows stale numbers, delete its `*_cache/` dir and re-render.
- Figure layout density is tunable via `out.width` (PCA panel: `"50%"` = 2/row default).
- `options(scipen = 9)` so numbers display normally.
- R line continuation: never `\`; lines continue when ending on an open operator (`+`, `,`, `|>`, `(`).
- Keep the expression-unit suffix (`.l2tpm` vs `.l2cpm`) consistent with the chosen mode across all Rmds.
