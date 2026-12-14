#!/bin/bash
# One line per finished sample: wall time, CPU-hours, and the two expensive steps -- the numbers to put
# next to another pipeline's. Reads the timing.tsv that 01_fastq_to_gvcf.sh writes for each sample.
#
# Usage:  scripts/timing_report.sh            (samples under $OUT of config.sh)
#         scripts/timing_report.sh /some/OUT  (another output folder)
# Also writes <OUT>/timing_all_steps.tsv with every step of every sample.
set -eo pipefail
PIPE_DIR=$(cd "$(dirname "$0")/.." && pwd)
if [ -n "$1" ]; then OUT=$1; else
  # shellcheck source=/dev/null
  source "${CONFIG:-$PIPE_DIR/config.sh}"
fi
ALL=$OUT/timing_all_steps.tsv
echo -e "sample\tstep\twall_seconds\tcpu_seconds\tcpu_hours\tpeak_memory_gb_largest_process" > "$ALL"
echo -e "sample\tcpus\tnode\twall_hours\tcpu_hours\tallocated_core_hours\talign_wall_h\thaplotypecaller_wall_h\tpairhmm"
for d in "$OUT"/logs/*/; do
  s=$(basename "$d"); [ -s "$d/timing.tsv" ] && [ -s "$d/status.txt" ] || continue
  case "$s" in _*) continue ;; esac
  grep -q '^DONE' "$d/status.txt" || continue
  awk -F'\t' -v s="$s" 'NR>1 && $1!="TOTAL" {print s"\t"$0}' "$d/timing.tsv" >> "$ALL"
  cpus=$(awk -F'\t' '$1=="cpus"{print $2}' "$d/job_info.txt"); node=$(awk -F'\t' '$1=="node"{print $2}' "$d/job_info.txt")
  hmm=$(grep -o -m1 'AVX-512\|AVX[0-9]*' "$d/gatk_native_code.txt" 2> /dev/null || echo unknown)
  awk -F'\t' -v s="$s" -v c="$cpus" -v n="$node" -v hmm="$hmm" '
    NR>1 && $1!="TOTAL" { w+=$2; cpu+=$3 }
    $1 ~ /^align_/ { aw+=$2 }
    $1=="haplotypecaller" { hw=$2 }
    END { printf "%s\t%s\t%s\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\t%s\n", s, c, n, w/3600, cpu/3600, w/3600*c, aw/3600, hw/3600, hmm }' "$d/timing.tsv"
done
