#!/bin/bash
#SBATCH --account=shartau
#SBATCH --partition=cas
#SBATCH --mail-user=magaleate.kostelnik@wsu.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --job-name=kallisto_index
#SBATCH --output=logs/%x.o%j
#SBATCH --error=logs/%x.e%j
#SBATCH --time=0-03:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G

# Builds the kallisto index for rainbow trout (Ensembl, USDA_OmykA_1.1)
# and a transcript -> gene table for tximport.

set -euo pipefail
type module >/dev/null 2>&1 || { set +u; source /etc/profile; set -u; }   # make sure "module" works
module load kallisto/0.48.0

cd ref

# Ensembl cDNA for rainbow trout. If this URL 404s, browse
# https://ftp.ensembl.org/pub/current_fasta/oncorhynchus_mykiss/cdna/
# and copy the current *.cdna.all.fa.gz file name.
CDNA_URL="https://ftp.ensembl.org/pub/current_fasta/oncorhynchus_mykiss/cdna/Oncorhynchus_mykiss.USDA_OmykA_1.1.cdna.all.fa.gz"
CDNA=$(basename "$CDNA_URL")

[ -s "$CDNA" ] || wget -q "$CDNA_URL"

# transcript -> gene table, taken straight from the FASTA headers
# header looks like: >ENSOMYT...1 cdna ... gene:ENSOMYG...1 ... gene_symbol:abc ...
zcat "$CDNA" | grep '^>' | awk '{
    tx=substr($1,2); gene=""; sym="";
    for(i=2;i<=NF;i++){
        if($i ~ /^gene:/)        gene=substr($i,6);
        if($i ~ /^gene_symbol:/) sym=substr($i,13);
    }
    print tx"\t"gene"\t"sym
}' > tx2gene.tsv

echo "transcripts: $(wc -l < tx2gene.tsv)"

kallisto index -i trout.idx "$CDNA"
echo "index built: $(ls -lh trout.idx)"
