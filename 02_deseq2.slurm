#!/bin/bash
#SBATCH --account=shartau
#SBATCH --partition=cas
#SBATCH --mail-user=magaleate.kostelnik@wsu.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --job-name=trout_deseq2
#SBATCH --output=logs/%x.o%j
#SBATCH --error=logs/%x.e%j
#SBATCH --time=0-02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G

set -eo pipefail
type module >/dev/null 2>&1 || source /etc/profile   # make sure "module" works
# R with DESeq2 preinstalled (class deg.r45 environment)
module use /data/lab/wisecaver/comp_toolkit/apps/modulefiles/
module load conda-env/deg.r45-py3.14.6

cd "$SLURM_SUBMIT_DIR"
Rscript 02_deseq2.R
