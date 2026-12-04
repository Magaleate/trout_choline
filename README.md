# Trout maternal-choline RNA-seq practice pipeline (Kamiak)

A step-by-step RNA-seq pipeline that goes from raw sequencing reads to a list of
genes that differ between two groups of fish. It runs on **Kamiak** computing
cluster using **Slurm** job scripts.

```
SRA download → fastp (clean reads) → kallisto (count reads) → tximport (genes) → DESeq2 (compare groups)
```

---

## Purpose

**Question:Does a stressor experienced by a rainbow trout mother change gene expression in her offspring?

This code was built and tested on a published dataset before using it on my own
maternal-stressor experiment. The practice dataset compares offspring from mothers
fed a **Low** choline diet vs a **Medium** (control) choline diet.

- **Dataset:** GEO [GSE243186](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243186) / BioProject PRJNA1017360 (Freij et al. 2024)
- **Samples:** 10 whole sac-fry at 0 days post-hatch (5 Low, 5 Medium) from families A, B and E
- **Sequencing:** Illumina NextSeq 500, paired-end, 2 × 76 bp reads

The same scripts can be reused on new data by changing only the sample list
(`samples.csv`) and the group labels.

---

## Setup

### Prerequisites

- these scripts use `--account=shartau` and `--partition=cas`; change them to yours
- Your email in the `#SBATCH --mail-user=` line of each `.slurm` file
- Access to the class R environment `conda-env/deg.r45-py3.14.6`

### Software (all loaded by the scripts; nothing to install)

| Program | Version | Loaded with | Used for |
| --- | --- | --- | --- |
| SRA Toolkit (`prefetch`, `fasterq-dump`) | 3.0.10 | `module load sratoolkit/3.0.10` | Downloading reads |
| fastp | 0.23.2 | `module load fastp/0.23.2` | Trimming reads + QC reports |
| kallisto | 0.48.0 | `module load kallisto/0.48.0` | Building the index + counting reads |
| R (tximport, DESeq2, ggplot2) | 4.5.3 | `module load conda-env/deg.r45-py3.14.6` | Statistics + plots |

> **Note:** `fastp` and `kallisto` are both "Conda Environment" modules on Kamiak, and
> only one can be loaded at a time. The script loads each one right before it is used.

### One-time setup

**1. Check that the R packages work.** Run these one line at a time:

```bash
idev --account=shartau --partition=cas -t 60 -c 2 --mem=8G   # wait for "Nodes ... are ready"
module use /data/lab/wisecaver/comp_toolkit/apps/modulefiles/
module load conda-env/deg.r45-py3.14.6
Rscript -e 'library(DESeq2); library(tximport); library(ggplot2); cat("R packages OK\n")'
exit                                                          # leave the compute node
```

If only tximport is missing: `Rscript -e 'BiocManager::install("tximport", ask=FALSE, update=FALSE)'`

**2. Make the project folders:**

```bash
mkdir -p ~/trout_choline
cd ~/trout_choline
mkdir -p logs qc quant results ref
```

Copy the scripts into `~/trout_choline/`.

**3. Make a scratch folder** for the big raw files (each sample is ~20 GB while it
is being processed, which is too much for the 100 GB home folder):

```bash
mkworkspace -n trout     # prints the path of your new scratch folder
```

Scratch folders expire after about two weeks. This is fine because only our temporary files go there.

### Where things live

```
~/trout_choline/                     <- HOME: scripts + everything you keep
    samples.csv                      <- your sample list (you make this)
    samples_extra.csv                <- optional family info (you make this)
    00_build_index.slurm
    run_sratools.slurm               <- download + fastp + kallisto, one sample per job
    02_deseq2.slurm                  <- runs 02_deseq2.R
    02_deseq2.R
    pca_explore.R                    <- optional, for exploring results
    ref/  quant/  qc/  results/  logs/

~/scratch/<your workspace>/          <- SCRATCH: big raw files (FASTQ) + per-sample job logs
```

---

## Input

| File | What it is | Where it comes from |
| --- | --- | --- |
| `samples.csv` | One row per sample: SRR number and group | You make it by hand |
| `samples_extra.csv` (optional) | One row per sample: SRR number and family | You make it from GEO sample titles |
| Raw reads (`SRR..._1.fastq.gz`, `SRR..._2.fastq.gz`) | Paired-end RNA-seq reads | Downloaded automatically from NCBI SRA in step 2|
| Trout transcriptome (`Oncorhynchus_mykiss.USDA_OmykA_1.1.cdna.all.fa.gz`) | Sequences of every known trout transcript | Downloaded automatically from Ensembl in step 1 |

**`samples.csv`** (all samples from the same timepoint; spell groups exactly `Low` and `Medium`):

```
Run,diet
SRR26059148,Low
SRR26059149,Low
SRR26059150,Medium
...
```

**`samples_extra.csv`** (optional; the analysis accounts for family):

```
Run,family
SRR26059148,E
SRR26059149,E
SRR26059150,B
...
```

Family labels are in the GEO sample titles (for example *"Whole sac-fry, Low choline,
Family B, Sire 2, 0-days post-hatch"*). They can be read from the GEO series matrix
file (`GSE243186_series_matrix.txt.gz`) and matched to SRR numbers using the SRA Run
Selector table (`SraRunTable.csv`, *Sample Name* column).

---

## Usage

Run the steps **in this order**. Wait for each step to finish before starting the next.
Check on jobs with `squeue -u $USER` (a job is finished when it is no longer listed).

### Step 1: Build the reference (once)

```bash
cd ~/trout_choline
sbatch 00_build_index.slurm
```

This downloads the trout transcriptome and builds two files in `ref/`:
`trout.idx` (the kallisto index) and `tx2gene.tsv` (which transcript belongs to which gene).

Check that it worked: `ls -lh ref/` should show `trout.idx` (~2 GB) and `tx2gene.tsv`.

### Step 2: Download, trim and count each sample (one job per sample)

Submit **from the scratch folder**, so the big files go there. Repeat the second
line for each SRR number in `samples.csv`, changing only the number:

```bash
cd ~/scratch/<your workspace>
export RUN=SRR26059148; sbatch --job-name=${RUN} ~/trout_choline/run_sratools.slurm
export RUN=SRR26059149; sbatch --job-name=${RUN} ~/trout_choline/run_sratools.slurm
```

`export RUN=...` tells the script which sample to work on. Each job then:

1. Downloads the reads (`prefetch` → `fasterq-dump` → `pigz`)
2. Cleans the reads and writes a QC report (`fastp`)
3. Counts reads per transcript (`kallisto quant`)
4. Deletes the temporary trimmed reads

Each job skips the download if that sample's `.fastq.gz` files are already there, and
skips the whole sample if it's already counted, so you can safely rerun it. If a job
fails, open its error log in the scratch folder: `cat SRR26059148.e*`.

### Step 3: Check quality

When all sample jobs are done:

```bash
grep -H p_pseudoaligned ~/trout_choline/quant/*/run_info.json
```

This prints the percent of reads matched to the trout transcriptome for every sample.
The rates should be similar to each other (ours: 48.6–65.8%). A sample far below the
others is a red flag.

Also open a few fastp reports (`~/trout_choline/qc/*.html`) and check that most reads
passed filtering and that ≥ 80% of bases are Q30 or higher.

### Step 4: Compare the groups (differential expression)

```bash
cd ~/trout_choline
sbatch 02_deseq2.slurm
cat logs/trout_deseq2.o*      # prints the number of significant genes
```

`02_deseq2.slurm` loads R and runs `02_deseq2.R`, which:

1. Reads `samples.csv` (and `samples_extra.csv` if it exists); Medium is the control group
2. Adds up transcript counts into one count per gene (tximport + `tx2gene.tsv`)
3. Uses the design `~ family + diet` if family info exists, otherwise `~ diet`
4. Removes very low-count genes (keeps genes with ≥ 10 reads in ≥ 3 samples)
5. Tests every gene for a Low vs Medium difference (DESeq2)
6. Saves the plots and results table (see **Output**)

### Step 5 (optional): Explore the results

Open a R Studio server with the `deg.r45` R kernel and run `pca_explore.R` one section
at a time. It loads `results/dds.rds`, so nothing has to be rerun. It makes:

- PCA plots colored by diet, family, or mapping rate (any PC vs any PC)
- A scree plot (how much variation each PC explains)
- The top genes driving PC1
- A sample-to-sample distance heatmap

To check one gene across all fish:

```r
plotCounts(dds, gene = "ENSOMYG00000065015.1", intgroup = c("family", "diet"))
```

Unnamed genes can be identified on [Ensembl](https://www.ensembl.org) (Orthologues page)
or with [BLASTp](https://blast.ncbi.nlm.nih.gov) against UniProtKB/Swiss-Prot.

---

## Output

### Final results (`~/trout_choline/results/`)

| File | What it is |
| --- | --- |
| `DE_Low_vs_Medium.csv` | **The main result.** Every gene with its fold change, p-value and adjusted p-value (`padj`), sorted from most to least significant. Genes with `padj < 0.05` are significant. |
| `MA_Low_vs_Medium.pdf` | Plot of every gene: expression level (x) vs fold change (y); significant genes in blue |
| `PCA_diet.pdf` | Plot of how similar the samples are overall, colored by diet |
| `dds.rds` | Saved DESeq2 object; load in R with `readRDS()` to make more plots without rerunning |

**Reading `DE_Low_vs_Medium.csv`:**

| Column | Meaning |
| --- | --- |
| `gene` / `symbol` | Ensembl gene ID / gene name (blank if the gene has no name yet) |
| `baseMean` | Average expression across all samples |
| `log2FoldChange` | Change in Low vs Medium: positive = higher in Low, negative = lower in Low (1 = doubled) |
| `padj` | Significance after correcting for testing thousands of genes; use this one |

### Intermediate files

| Location | Files | Kept? |
| --- | --- | --- |
| `~/trout_choline/ref/` | `trout.idx`, `tx2gene.tsv`, transcriptome FASTA | Yes |
| `~/trout_choline/qc/` | `SRR....fastp.html` / `.json` (QC reports) | Yes |
| `~/trout_choline/quant/SRR.../` | `abundance.tsv` (counts per transcript), `run_info.json` (mapping rate) | Yes |
| `~/trout_choline/logs/` | Logs for the index and DESeq2 jobs | Yes |
| Scratch folder | `SRR..._1.fastq.gz`, `SRR..._2.fastq.gz` (raw reads), per-sample job logs | Until scratch expires |
| Scratch folder | `.sra` downloads, trimmed reads | No, deleted automatically |

---

## References

- Freij KW, Cleveland BM, Biga PR. 2024. Maternal dietary choline levels cause transcriptome shifts due to genotype-by-diet interactions in rainbow trout (*Oncorhynchus mykiss*). *Comp Biochem Physiol D* 49:101193.
- Chen S, et al. 2018. fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* 34(17):i884–i890.
- Bray NL, et al. 2016. Near-optimal probabilistic RNA-seq quantification. *Nature Biotechnology* 34(5):525–527.
- Soneson C, Love MI, Robinson MD. 2015. Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. *F1000Research* 4:1521.
- Love MI, Huber W, Anders S. 2014. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550.
