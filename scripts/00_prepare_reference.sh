#!/bin/bash
#SBATCH --job-name=prep_ref
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=08:00:00
#SBATCH --output=prep_ref.%j.out
#
# Step 0 (once per reference): build the three indexes the pipeline needs, next to the reference FASTA.
#   samtools faidx                 -> reference.fa.fai
#   gatk CreateSequenceDictionary  -> reference.dict
#   bwa-mem2 index                 -> reference.fa.{0123,amb,ann,bwt.2bit.64,pac}
# Indexes that already exist are left alone, so it is safe to run again.
#
# Usage, from the top folder of this repository:   sbatch -A <account> scripts/00_prepare_reference.sh
# Memory: bwa-mem2 index needs roughly 28 GB per Gb of genome (about 60 GB for maize); raise --mem for bigger genomes.
set -eo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd); [ -f "$HERE/scripts/common.sh" ] || HERE=${SLURM_SUBMIT_DIR:-$HERE}
PIPE_DIR=${PIPE_DIR:-$HERE}
# shellcheck source=scripts/common.sh
source "$PIPE_DIR/scripts/common.sh" || { echo "ERROR: run this from the top folder of the repository" >&2; exit 2; }
load_software samtools bwa-mem2 gatk

[ -s "$REF" ] || { echo "ERROR: reference FASTA not found: $REF (set REF in $CONFIG)" >&2; exit 2; }
LOG=$OUT/logs/_reference; mkdir -p "$LOG"

[ -s "$REF.fai" ]           || step faidx      samtools faidx "$REF"
[ -s "${REF%.*}.dict" ]     || step dictionary gatk CreateSequenceDictionary -R "$REF" -O "${REF%.*}.dict"
[ -s "$REF.bwt.2bit.64" ]   || step bwa_index  bwa-mem2 index "$REF"

echo "Reference ready: $REF ($(wc -l < "$REF.fai") contigs, $(awk '{s+=$2} END {printf "%.1f", s/1e6}' "$REF.fai") Mb)"
