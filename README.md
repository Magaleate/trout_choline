# Trout maternal-choline RNA-seq practice pipeline 

Dataset: GSE243186 / PRJNA1017360 — offspring (whole fry) from mothers fed
Low / Medium / High choline. Paired-end 2x101 bp, NextSeq 500.
Comparison: Low vs Medium choline, one timepoint.

Pipeline: SRA download -> fastp -> kallisto -> tximport -> DESeq2
Software: Kamiak modules (sratoolkit/3.0.10, fastp/0.23.2, kallisto/0.48.0, r/4.5.3)

## Where things live

```
~/trout_choline/                 <- project. Scripts + everything you keep.
    samples.csv                  <- made by hand in Step 1 (Run,diet)
    00_build_index.slurm         <- bulids the trout index for kallisto to use
    run_sratools.slurm           <- download + fastp + kallisto, one sample per job
    02_deseq2.slurm              <- runs 02_deseq2.R
    02_deseq2.R
    ref/  quant/  qc/  results/  logs/     <- make these folders so that the slurms automatically send it to these

~/scratch/20261105_151229/lab_09/  <- make a scratch, this is what mine was called-big raw files (FASTQ). Scratch expires,
                                      which is fine once kallisto is done.
```

## Step 0 — check R packages (once)

DESeq2 is preinstalled in the class deg.r45 environment. In a terminal:

```bash
idev --account=shartau --partition=cas -t 120 -c 4 --mem=16G
module use /data/lab/wisecaver/comp_toolkit/apps/modulefiles/
module load conda-env/deg.r45-py3.14.6
Rscript -e 'library(DESeq2); library(tximport); library(ggplot2); cat("R packages OK\n")'
exit
```

## Step 1 — folders and your sample list (by hand)

```bash
cd ~/trout_choline
mkdir -p logs qc quant results ref
```

Make `samples.csv` listing each SRR number and its diet that I wanted to compare:

```
Run,diet 
SRR26059130,Low                   <-format it like this with however many samples
SRR26059131,Low
SRR...,Medium
```

The R script reads this file to know which samples are Low and which are Medium.

## Step 2 — build the kallisto index (once)

```bash
cd ~/trout_choline
sbatch 00_build_index.slurm
```

Wait until it finishes and `ref/trout.idx` exists before Step 3.

## Step 3 — download, trim, quantify every sample

Submit from the scratch folder so the big files land there, do one sample at a time
(repeat the export + sbatch lines for each SRR number in samples.csv):

```bash
cd ~/scratch/20261105_151229/lab_09
export RUN=SRR26059130; sbatch --job-name=${RUN} ~/trout_choline/run_sratools.slurm
export RUN=SRR26059131; sbatch --job-name=${RUN} ~/trout_choline/run_sratools.slurm
squeue -u $USER
```

Each job skips the download if that sample's .fastq.gz files are already there,
and skips the whole sample if it's already quantified, so you can safely rerun.
Logs (`SRRxxxx.o<jobid>`, `SRRxxxx.e<jobid>`) are in the scratch folder.

When all are done, check the mapping rate for every sample:

```bash
grep -H p_pseudoaligned ~/trout_choline/quant/*/run_info.json   # want roughly > 60-70%
```

fastp QC reports (open the .html files) are in `~/trout_choline/qc/`.

## Step 4 — differential expression

```bash
cd ~/trout_choline
sbatch 02_deseq2.slurm
```

Outputs in `results/`: PCA plot, `DE_Low_vs_Medium.csv` (all genes, sorted by padj), and an MA plot.

## Family info (optional)

If you find which family each fish came from (GSM sample titles on GEO), make a
file `samples_extra.csv` with columns `Run,family`. The R script will pick it up
automatically and use `~ family + diet`. Otherwise it uses `~ diet`.
