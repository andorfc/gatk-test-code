#!/bin/bash
# Submit one 01_fastq_to_gvcf.sh job per sample listed in a sample sheet.
#
# Sample sheet: tab-separated, three columns, no header needed (lines starting with # are ignored):
#     sample_name <tab> /full/path/R1.fastq.gz <tab> /full/path/R2.fastq.gz
# A sample with several FASTQ pairs (lanes, runs) gets one line per pair, all with the same sample name.
#
# Usage, from the top folder of this repository (run it on the login node; it only calls sbatch):
#     scripts/submit_samples.sh samples.tsv -A <account> [any other sbatch options, e.g. -c 32 --mem=192G]
#     DRY_RUN=1 scripts/submit_samples.sh samples.tsv -A <account>      # print the sbatch commands, submit nothing
# Samples whose gVCF already exists are skipped.
set -eo pipefail
PIPE_DIR=$(cd "$(dirname "$0")/.." && pwd)
CONFIG=${CONFIG:-$PIPE_DIR/config.sh}
# shellcheck source=/dev/null
source "$CONFIG"

[ $# -ge 1 ] && [ -s "$1" ] || { echo "usage: submit_samples.sh <samples.tsv> [sbatch options]" >&2; exit 2; }
SHEET=$1; shift
mkdir -p "$OUT/logs"

grep -v '^#' "$SHEET" | awk -F'\t' 'NF>=3 && $1!="sample_name" && $1!="sample" {print $1}' | awk '!seen[$0]++' | while read -r SID; do
  if [ -s "$OUT/results/$SID/$SID.g.vcf.gz.tbi" ]; then echo "skip $SID: gVCF already exists"; continue; fi
  # every R1 R2 pair of this sample, in sheet order
  mapfile -t FQ < <(awk -F'\t' -v s="$SID" '$1==s {print $2; print $3}' "$SHEET")
  CMD=(sbatch "$@" -J "gvcf_$SID" -o "$OUT/logs/$SID.%j.out" --export="ALL,PIPE_DIR=$PIPE_DIR,CONFIG=$CONFIG"
       "$PIPE_DIR/scripts/01_fastq_to_gvcf.sh" "$SID" "${FQ[@]}")
  if [ "${DRY_RUN:-0}" = 1 ]; then echo "${CMD[*]}"; else echo -n "$SID: "; "${CMD[@]}"; fi
done
