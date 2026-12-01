#!/bin/bash
#SBATCH --job-name=sratools
#SBATCH --account=shartau            # generally, set to either class, project, or your PIs last name
#SBATCH --partition=cas              # can use cas if that partition is available to you
#SBATCH --mail-user=magaleate.kostelnik@wsu.edu
#SBATCH --mail-type=END,FAIL         # options include BEGIN,END,FAIL many people remove END to reduce emails
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=0-08:00:00
#SBATCH --output=%x.o%j              # standard output file formatted: [jobname].o[jobid]
#SBATCH --error=%x.e%j               # error output file formatted: [jobname].e[jobid]

# One sample, start to finish: download from SRA -> trim (fastp) -> quantify (kallisto).
# Big files stay in the folder you submit from (your scratch folder).
# Results you keep go to ~/trout_choline (quant/ and qc/).
#
# Build the kallisto index first (sbatch 00_build_index.slurm from ~/trout_choline).
#
# USAGE (submit from your scratch folder):
#   export RUN=SRR26059130; sbatch --job-name=${RUN} ~/trout_choline/run_sratools.slurm
#   (repeat with each SRR number)

set -eo pipefail

#User specified variables
PROJ=$HOME/trout_choline              # where results are saved
IDX=$PROJ/ref/trout.idx               # kallisto index made by 00_build_index.slurm
THREADS=$SLURM_CPUS_PER_TASK

# check before doing anything
if [ -z "$RUN" ]; then
    echo "ERROR: RUN is not set. Use: export RUN=SRRxxxxxxx; sbatch ... run_sratools.slurm"
    exit 1
fi
if [ ! -s "$IDX" ]; then
    echo "ERROR: kallisto index not found at $IDX. Run 00_build_index.slurm first."
    exit 1
fi
if [ -s "$PROJ/quant/$RUN/abundance.tsv" ]; then
    echo "$RUN already quantified, skipping"; exit 0
fi

# make sure the "module" command works
type module >/dev/null 2>&1 || source /etc/profile

# NOTE: fastp and kallisto are both "Conda Environment" modules on Kamiak, and
# only one of those can be loaded at a time, so each is loaded right before it's used.

# 1. get data (skipped if the .fastq.gz files are already here from an earlier run)
if [ -s "${RUN}_1.fastq.gz" ] && [ -s "${RUN}_2.fastq.gz" ]; then
    echo "$RUN fastq.gz files already downloaded, skipping download"
else
    module load sratoolkit/3.0.10
    prefetch $RUN --max-size 50G
    fasterq-dump $RUN -e $THREADS --split-files -p
    if command -v pigz >/dev/null 2>&1; then
        pigz -p $THREADS ${RUN}*.fastq
    else
        gzip ${RUN}*.fastq             # slower backup if pigz isn't installed
    fi
    rm -r ./$RUN                      # remove the .sra download, fastq.gz files are kept
fi

# 2. trim adapters / low-quality bases, make a QC report
module load fastp/0.23.2
mkdir -p $PROJ/qc $PROJ/quant/$RUN
fastp -i ${RUN}_1.fastq.gz -I ${RUN}_2.fastq.gz \
      -o ${RUN}_1.trim.fq.gz -O ${RUN}_2.trim.fq.gz \
      --detect_adapter_for_pe -w $THREADS \
      -j $PROJ/qc/${RUN}.fastp.json -h $PROJ/qc/${RUN}.fastp.html

# 3. quantify against the trout transcriptome (paired-end)
module load kallisto/0.48.0           # this swaps fastp out, which is fine now
kallisto quant -i $IDX -o $PROJ/quant/$RUN -t $THREADS \
      ${RUN}_1.trim.fq.gz ${RUN}_2.trim.fq.gz

# 4. clean up trimmed reads (not needed after kallisto)
rm -f ${RUN}_1.trim.fq.gz ${RUN}_2.trim.fq.gz

echo "pseudoalignment rate for $RUN:"
grep p_pseudoaligned $PROJ/quant/$RUN/run_info.json
echo "$RUN finished"
