#!/bin/bash
#SBATCH --job-name=gvcf2vcf
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=192G
#SBATCH --time=12:00:00
#SBATCH --output=gvcf2vcf.%j.out
#
# Step 2: gVCF -> VCF with gatk GenotypeGVCFs, region by region in parallel. This is the file to compare
# with a VCF from another caller (see scripts/03_compare_vcfs.sh).
#
#   one gVCF      : GenotypeGVCFs on that sample alone
#   several gVCFs : CombineGVCFs then GenotypeGVCFs (joint genotypes). Meant for a handful of samples;
#                   for hundreds, GenomicsDBImport scales better and is not part of this package.
#
# Usage, from the top folder of this repository:
#   sbatch -A <account> scripts/02_gvcf_to_vcf.sh <name> <sample.g.vcf.gz> [<more.g.vcf.gz> ...]
# Output: $OUT/vcf/<name>.vcf.gz (+ .tbi)
set -eo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd); [ -f "$HERE/scripts/common.sh" ] || HERE=${SLURM_SUBMIT_DIR:-$HERE}
PIPE_DIR=${PIPE_DIR:-$HERE}
# shellcheck source=scripts/common.sh
source "$PIPE_DIR/scripts/common.sh" || { echo "ERROR: run this from the top folder of the repository" >&2; exit 2; }

[ $# -ge 2 ] || { echo "usage: 02_gvcf_to_vcf.sh <name> <sample.g.vcf.gz> [<more.g.vcf.gz> ...]" >&2; exit 2; }
NAME=$1; shift
for f in "$@"; do [ -s "$f" ] || { echo "ERROR: gVCF not found: $f" >&2; exit 2; }; done

load_software gatk parallel
need_reference

LOG=$OUT/logs/_vcf_$NAME; WORK=$WORK_BASE/_vcf_$NAME; VCF=$OUT/vcf/$NAME.vcf.gz
mkdir -p "$LOG" "$WORK/tmp" "$OUT/vcf"
echo -e "$(date '+%F %T')\tjob_start\t${SLURM_JOB_ID:-none}" >> "$LOG/steps.log"
job_info
printf '%s\n' "$@" > "$LOG/input_gvcfs.txt"
VARGS=""; for f in "$@"; do VARGS="$VARGS -V $f"; done
NGVCF=$#

make_chunks "$LOG/chunks.txt"
genotype_chunk() {  # genotype_chunk <chunk number> <contig:start-end>
  local out java; out=$WORK/$(printf 'chunk_%05d' "$1")
  java="-Xmx$JOINT_JAVA_MEM -XX:ParallelGCThreads=1 -Djava.io.tmpdir=$WORK/tmp"
  [ -s "$out.vcf.gz.tbi" ] && return 0
  {
    if [ "$NGVCF" -gt 1 ]; then
      # shellcheck disable=SC2086
      gatk --java-options "$java" CombineGVCFs -R "$REF" $VARGS -L "$2" -O "$out.combined.g.vcf.gz" && \
      gatk --java-options "$java" GenotypeGVCFs -R "$REF" -V "$out.combined.g.vcf.gz" -L "$2" -O "$out.part.vcf.gz" && \
      rm -f "$out.combined.g.vcf.gz" "$out.combined.g.vcf.gz.tbi"
    else
      # shellcheck disable=SC2086
      gatk --java-options "$java" GenotypeGVCFs -R "$REF" $VARGS -L "$2" -O "$out.part.vcf.gz"
    fi
  } > "$out.log" 2>&1 || { cp "$out.log" "$LOG/FAILED_$(basename "$out").log"; return 1; }
  mv "$out.part.vcf.gz" "$out.vcf.gz"; mv "$out.part.vcf.gz.tbi" "$out.vcf.gz.tbi"
}
export -f genotype_chunk
export REF WORK LOG VARGS NGVCF JOINT_JAVA_MEM

step genotype parallel -j "$NT" --joblog "$LOG/joblog.tsv" genotype_chunk '{#}' '{}' :::: "$LOG/chunks.txt"

NCHUNK=$(wc -l < "$LOG/chunks.txt")
for i in $(seq 1 "$NCHUNK"); do printf '%s/chunk_%05d.vcf.gz\n' "$WORK" "$i"; done > "$WORK/vcf_parts.list"
step gather    bash -c 'gatk GatherVcfs -I "$1" -O "$2" > "$3" 2>&1' _ "$WORK/vcf_parts.list" "$VCF" "$LOG/gather.log"
step index_vcf bash -c 'gatk IndexFeatureFile -I "$1" >> "$2" 2>&1' _ "$VCF" "$LOG/gather.log"

write_timing
rm -rf "$WORK"
echo "Done: $VCF"
cat "$LOG/timing.tsv"
