#!/bin/bash
#SBATCH --job-name=fq2gvcf
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=288G
#SBATCH --time=1-00:00:00
#SBATCH --constraint=AVX512
#SBATCH --output=fq2gvcf.%j.out
#
# Step 1: one sample, paired FASTQ -> duplicate-marked BAM -> gVCF, on one node.
#
#   bwa-mem2 mem | samtools fixmate | samtools sort      one BAM per FASTQ pair, read group per pair
#   samtools merge (only if several pairs) | markdup     -> results/<sample>/<sample>.md.bam
#   gatk HaplotypeCaller -ERC GVCF                       one process per region per CPU (GNU parallel)
#   gatk GatherVcfs + IndexFeatureFile                   -> results/<sample>/<sample>.g.vcf.gz
#
# What makes it fast (the settings behind the ~3 h maize benchmark on 48 CPUs):
#   * HaplotypeCaller is not multi-threaded, so the genome is cut into CHUNK_BP regions and one
#     single-threaded HaplotypeCaller runs per CPU.
#   * --pair-hmm-implementation AVX_LOGLESS_CACHING_OMP and --smith-waterman FASTEST_AVAILABLE make GATK
#     use the Intel native (AVX-512 where the CPU has it) PairHMM and Smith-Waterman instead of Java.
#   * bwa-mem2 -K 100000000 fixes the batch size, so the alignment is the same whatever the thread count.
#
# Usage, from the top folder of this repository:
#   sbatch -A <account> scripts/01_fastq_to_gvcf.sh <sample> <R1.fastq.gz> <R2.fastq.gz> [<R1> <R2> ...]
# A sample sequenced on several lanes or runs: list every R1 R2 pair; they are merged before duplicate marking.
# A failed or timed-out job can be resubmitted with the same command: finished parts are not redone.
set -eo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd); [ -f "$HERE/scripts/common.sh" ] || HERE=${SLURM_SUBMIT_DIR:-$HERE}
PIPE_DIR=${PIPE_DIR:-$HERE}
# shellcheck source=scripts/common.sh
source "$PIPE_DIR/scripts/common.sh" || { echo "ERROR: run this from the top folder of the repository" >&2; exit 2; }

if [ $# -lt 3 ] || [ $(( ($# - 1) % 2 )) -ne 0 ]; then
  echo "usage: 01_fastq_to_gvcf.sh <sample> <R1.fastq.gz> <R2.fastq.gz> [<R1> <R2> ...]" >&2; exit 2
fi
SID=$1; shift
for f in "$@"; do [ -s "$f" ] || { echo "ERROR: FASTQ file not found: $f" >&2; exit 2; }; done

load_software samtools bwa-mem2 gatk parallel
need_reference

LOG=$OUT/logs/$SID; RES=$OUT/results/$SID; WORK=$WORK_BASE/$SID
BAM=$RES/$SID.md.bam; GVCF=$RES/$SID.g.vcf.gz
if [ -s "$GVCF.tbi" ]; then echo "Already done: $GVCF (delete it to run $SID again)"; exit 0; fi
mkdir -p "$LOG" "$RES" "$WORK/hc" "$WORK/tmp"
echo -e "$(date '+%F %T')\tjob_start\t${SLURM_JOB_ID:-none}" >> "$LOG/steps.log"
job_info
echo -e "RUNNING\t$(date '+%F %T')\tjob ${SLURM_JOB_ID:-none}\t$(hostname)" > "$LOG/status.txt"
trap 'rc=$?; [ $rc -eq 0 ] || echo -e "FAILED\t$(date "+%F %T")\tjob ${SLURM_JOB_ID:-none}\texit $rc, last step: $(tail -1 "$LOG/steps.log" | cut -f2,3 | tr "\t" " ")" > "$LOG/status.txt"' EXIT
T0=$(date +%s)

# Threads. On 48 CPUs: bwa-mem2 gets all of them (fastp, if used, takes 8 and bwa-mem2 12 fewer);
# fixmate 4 and sort 8 run alongside, as in the production runs.
if [ "$NT" -ge 24 ]; then TRIM_T=8; FIX_T=4; SORT_T=8; ST=16; else TRIM_T=2; FIX_T=1; SORT_T=2; ST=$NT; fi
if [ -n "$FASTP" ] && [ "$NT" -ge 24 ]; then BWA_T=$((NT - 12)); else BWA_T=$NT; fi

# ---------------------------------------------------------------------------------------------------
# 1. Align each FASTQ pair: (fastp |) bwa-mem2 | fixmate | coordinate sort
# ---------------------------------------------------------------------------------------------------
align_pair() {  # align_pair <R1> <R2> <read group> <lane number>
  set -eo pipefail
  if [ -n "$FASTP" ]; then
    "$FASTP" -i "$1" -I "$2" --stdout -w "$TRIM_T" -j "$LOG/fastp_$4.json" -h "$LOG/fastp_$4.html" 2> "$LOG/fastp_$4.log" \
      | bwa-mem2 mem -p -K 100000000 -t "$BWA_T" -R "$3" "$REF" - 2> "$LOG/bwamem2_$4.log"
  else
    bwa-mem2 mem -K 100000000 -t "$BWA_T" -R "$3" "$REF" "$1" "$2" 2> "$LOG/bwamem2_$4.log"
  fi \
    | samtools fixmate -@ "$FIX_T" -m -u - - \
    | samtools sort -@ "$SORT_T" -m "$SORT_MEM" -T "$WORK/lane$4.srt" -o "$WORK/lane$4.part.bam" -
  mv "$WORK/lane$4.part.bam" "$WORK/lane$4.bam"
}
export -f align_pair
export FASTP TRIM_T BWA_T FIX_T SORT_T SORT_MEM REF LOG WORK

if [ -e "$BAM.ok" ]; then
  echo "Alignment already finished for $SID -- using $BAM"
else
  LANES=(); n=0
  while [ $# -gt 0 ]; do
    n=$((n + 1)); R1=$1; R2=$2; shift 2
    RG="@RG\tID:$SID.$n\tSM:$SID\tLB:$SID\tPL:ILLUMINA\tPU:$SID.$n"
    [ -s "$WORK/lane$n.bam" ] || step align_$n bash -c 'align_pair "$@"' _ "$R1" "$R2" "$RG" "$n"
    LANES+=("$WORK/lane$n.bam")
  done

  # -------------------------------------------------------------------------------------------------
  # 2. Merge the pairs (if more than one), mark duplicates, index
  # -------------------------------------------------------------------------------------------------
  if [ "$n" -gt 1 ]; then
    step merge samtools merge -@ "$ST" -f "$WORK/merged.bam" "${LANES[@]}"
    IN=$WORK/merged.bam
  else
    IN=${LANES[0]}
  fi
  step markdup  samtools markdup -@ "$ST" -f "$LOG/markdup_stats.txt" "$IN" "$BAM"
  step index    samtools index -@ "$ST" "$BAM"
  step flagstat bash -c 'samtools flagstat -@ "$1" "$2" > "$3"' _ "$ST" "$BAM" "$LOG/flagstat.txt"
  [ -z "$MOSDEPTH" ] || step mosdepth "$MOSDEPTH" -t 8 -n --fast-mode -Q 20 "$LOG/$SID" "$BAM"
  touch "$BAM.ok"
  rm -f "$WORK"/lane*.bam "$WORK/merged.bam"
fi

# ---------------------------------------------------------------------------------------------------
# 3. HaplotypeCaller in gVCF mode: one single-threaded process per region, $NT at a time
# ---------------------------------------------------------------------------------------------------
make_chunks "$LOG/chunks.txt"
hc_chunk() {  # hc_chunk <chunk number> <contig:start-end>
  local out; out=$WORK/hc/$(printf 'chunk_%05d' "$1")
  [ -s "$out.g.vcf.gz.tbi" ] && return 0          # finished in an earlier attempt
  gatk --java-options "-Xmx$HC_JAVA_MEM -XX:ParallelGCThreads=1 -Djava.io.tmpdir=$WORK/tmp" HaplotypeCaller \
      -R "$REF" -I "$BAM" -L "$2" -ERC GVCF \
      --native-pair-hmm-threads 1 \
      --pair-hmm-implementation AVX_LOGLESS_CACHING_OMP \
      --smith-waterman FASTEST_AVAILABLE \
      -O "$out.part.g.vcf.gz" > "$out.log" 2>&1 \
    || { cp "$out.log" "$LOG/hc_FAILED_$(basename "$out").log"; return 1; }
  mv "$out.part.g.vcf.gz" "$out.g.vcf.gz"; mv "$out.part.g.vcf.gz.tbi" "$out.g.vcf.gz.tbi"
}
export -f hc_chunk
export BAM HC_JAVA_MEM

step haplotypecaller parallel -j "$NT" --joblog "$LOG/hc_joblog.tsv" hc_chunk '{#}' '{}' :::: "$LOG/chunks.txt"

# Which PairHMM and Smith-Waterman code GATK actually used (AVX-512 is what you want to see here)
{ grep -h -o -m1 'IntelPairHmm - Using.*' "$WORK"/hc/chunk_*.log | sort | uniq -c
  grep -h -o -m1 'IntelSmithWaterman.*\|SmithWaterman.*implementation.*' "$WORK"/hc/chunk_*.log | sort | uniq -c
} > "$LOG/gatk_native_code.txt" 2> /dev/null || true

# ---------------------------------------------------------------------------------------------------
# 4. Join the per-region gVCFs, in genome order, into one indexed gVCF
# ---------------------------------------------------------------------------------------------------
NCHUNK=$(wc -l < "$LOG/chunks.txt")
for i in $(seq 1 "$NCHUNK"); do printf '%s/hc/chunk_%05d.g.vcf.gz\n' "$WORK" "$i"; done > "$WORK/gvcf_parts.list"
step gather       bash -c 'gatk GatherVcfs -I "$1" -O "$2" > "$3" 2>&1' _ "$WORK/gvcf_parts.list" "$GVCF" "$LOG/gather.log"
step index_gvcf   bash -c 'gatk IndexFeatureFile -I "$1" >> "$2" 2>&1' _ "$GVCF" "$LOG/gather.log"

# ---------------------------------------------------------------------------------------------------
# 5. Timing table, clean up
# ---------------------------------------------------------------------------------------------------
write_timing
awk -F'\t' 'NR>1 {w+=$2; c+=$3} END {printf "TOTAL\t%.0f\t%.0f\t%.3f\t\n", w, c, c/3600}' "$LOG/timing.tsv" >> "$LOG/timing.tsv"
WALL=$(( $(date +%s) - T0 ))
rm -rf "$WORK"
[ "$KEEP_BAM" = 1 ] || rm -f "$BAM" "$BAM.bai" "$BAM.ok"
ls -l "$RES" > "$LOG/output_sizes.txt"
echo -e "DONE\t$(date '+%F %T')\tjob ${SLURM_JOB_ID:-none}\twall ${WALL}s on $NT CPUs" > "$LOG/status.txt"
echo "Done: $GVCF"
cat "$LOG/timing.tsv"
