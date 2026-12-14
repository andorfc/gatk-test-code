#!/bin/bash
#SBATCH --job-name=gatk_selftest
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=00:30:00
#SBATCH --constraint=AVX512
#SBATCH --output=gatk_selftest.%j.out
#
# Self-test: runs every step of the pipeline on a tiny simulated data set whose variants are known,
# then checks the results. Takes a few minutes on 8 CPUs and needs no input from you:
# only MODULES (and FASTP, if you set it) are taken from config.sh.
#
# Usage, from the top folder of this repository:
#     sbatch -A <account> test/run_test.sh [<folder for the test output>]      (default: ./selftest_out)
# or, inside an interactive job:   bash test/run_test.sh
# The last line of the output is SELF-TEST PASSED or SELF-TEST FAILED.
set -eo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd); [ -f "$HERE/scripts/common.sh" ] || HERE=${SLURM_SUBMIT_DIR:-$HERE}
export PIPE_DIR=${PIPE_DIR:-$HERE}
BASE_CONFIG=${CONFIG:-$PIPE_DIR/config.sh}
TEST=$(mkdir -p "${1:-$PWD/selftest_out}" && cd "${1:-$PWD/selftest_out}" && pwd)
D=$TEST/data; S=$PIPE_DIR/scripts
rm -rf "$TEST/run" "$D"

echo "== 1. simulate a reference, two samples and their true variants"
python3 "$PIPE_DIR/test/make_test_data.py" "$D"

# Test configuration = your config.sh (for MODULES, FASTP) with the reference, output and chunk size replaced
{ echo "source '$BASE_CONFIG'"
  echo "REF='$D/ref.fa'; OUT='$TEST/run'; WORK_BASE='$TEST/run/work'; CHROMS=''; CHUNK_BP=40000; KEEP_BAM=1"
} > "$TEST/test_config.sh"
export CONFIG=$TEST/test_config.sh
# shellcheck source=scripts/common.sh
source "$S/common.sh"
load_software samtools bcftools

echo "== 2. index the reference";                           bash "$S/00_prepare_reference.sh"
echo "== 3. testA: two FASTQ pairs -> BAM -> gVCF";         bash "$S/01_fastq_to_gvcf.sh" testA "$D/testA_L1_R1.fastq.gz" "$D/testA_L1_R2.fastq.gz" "$D/testA_L2_R1.fastq.gz" "$D/testA_L2_R2.fastq.gz" > "$TEST/testA.log" 2>&1 || { tail -30 "$TEST/testA.log"; echo "SELF-TEST FAILED (testA did not finish)"; exit 1; }
echo "== 4. testB: one FASTQ pair -> BAM -> gVCF";          bash "$S/01_fastq_to_gvcf.sh" testB "$D/testB_R1.fastq.gz" "$D/testB_R2.fastq.gz" > "$TEST/testB.log" 2>&1 || { tail -30 "$TEST/testB.log"; echo "SELF-TEST FAILED (testB did not finish)"; exit 1; }
echo "== 5. gVCF -> VCF: testA alone, then testA and testB together"
bash "$S/02_gvcf_to_vcf.sh" testA "$OUT/results/testA/testA.g.vcf.gz" > "$TEST/vcf_testA.log" 2>&1 || { tail -30 "$TEST/vcf_testA.log"; echo "SELF-TEST FAILED (02 single)"; exit 1; }
bash "$S/02_gvcf_to_vcf.sh" both  "$OUT/results/testA/testA.g.vcf.gz" "$OUT/results/testB/testB.g.vcf.gz" > "$TEST/vcf_both.log" 2>&1 || { tail -30 "$TEST/vcf_both.log"; echo "SELF-TEST FAILED (02 joint)"; exit 1; }
echo "== 6. compare the calls with the truth"
bash "$S/03_compare_vcfs.sh" "$D/truth_testA.vcf" "$OUT/vcf/testA.vcf.gz" > "$TEST/truth_vs_testA.tsv"
bash "$S/03_compare_vcfs.sh" "$D/truth_testB.vcf" "$OUT/vcf/both.vcf.gz" testB testB > "$TEST/truth_vs_testB_joint.tsv"

pretty() { if type -P column > /dev/null; then column -t -s $'\t'; else cat; fi; }
echo; echo "== checks"
FAIL=0
check() {  # check <description> <command that succeeds when the check passes>
  if eval "$2" > /dev/null 2>&1; then echo "  ok    $1"; else echo "  FAIL  $1"; FAIL=1; fi
}
GENOME=$(awk '{s+=$2} END {print s}' "$REF.fai")
for s in testA testB; do
  R=$OUT/results/$s; L=$OUT/logs/$s
  check "$s: status is DONE"                       "grep -q '^DONE' $L/status.txt"
  check "$s: BAM passes samtools quickcheck"       "samtools quickcheck $R/$s.md.bam"
  if [ -z "$FASTP" ]; then
    check "$s: every input read is in the BAM"     "[ \$(samtools view -c -F 0x900 $R/$s.md.bam) -eq \$(( 2 * \$(cat $D/read_pairs_$s.txt) )) ]"
  fi
  check "$s: more than 99% of reads mapped"        "[ \$(samtools view -c -F 0x904 $R/$s.md.bam) -gt \$(( 2 * \$(cat $D/read_pairs_$s.txt) * 99 / 100 )) ]"
  check "$s: gVCF is indexed"                      "[ -s $R/$s.g.vcf.gz.tbi ]"
  # the gVCF must cover every base of every contig exactly once across the region boundaries
  COVERED=$(bcftools query -f '%CHROM\t%POS\t%INFO/END\t%REF\n' "$R/$s.g.vcf.gz" \
     | awk -F'\t' '{e=($3=="."?$2+length($4)-1:$3); if ($1!=c) {c=$1; last=0} if (e>last) {n+=e-(($2>last)?$2-1:last); last=e}} END {print n+0}')
  check "$s: gVCF covers the whole genome ($COVERED of $GENOME bp)"  "[ $COVERED -eq $GENOME ]"
  check "$s: GATK used the native PairHMM"         "grep -q 'IntelPairHmm - Using' $L/gatk_native_code.txt"
  check "$s: timing table written"                 "grep -q '^haplotypecaller' $L/timing.tsv"
done
check "testA: read groups of both lanes are in the BAM"  "[ \$(samtools view -H $OUT/results/testA/testA.md.bam | grep -c '^@RG') -eq 2 ]"
check "joint VCF has both samples"                 "[ \$(bcftools query -l $OUT/vcf/both.vcf.gz | wc -l) -eq 2 ]"
# accuracy against the simulated truth: columns 10 = truth found, 11 = calls that are true, 12 = genotype agreement
acc() { awk -F'\t' -v s="$2" -v c="$3" '$3==s {print $c}' "$1"; }
for f in truth_vs_testA truth_vs_testB_joint; do
  check "$f: SNPs found >= 99%"            "awk 'BEGIN{exit !($(acc "$TEST/$f.tsv" snp 10) >= 0.99)}'"
  check "$f: SNP calls true >= 99%"        "awk 'BEGIN{exit !($(acc "$TEST/$f.tsv" snp 11) >= 0.99)}'"
  check "$f: SNP genotypes agree >= 99%"   "awk 'BEGIN{exit !($(acc "$TEST/$f.tsv" snp 12) >= 0.99)}'"
  check "$f: indels found >= 95%"          "awk 'BEGIN{exit !($(acc "$TEST/$f.tsv" indel 10) >= 0.95)}'"
  check "$f: indel calls true >= 95%"      "awk 'BEGIN{exit !($(acc "$TEST/$f.tsv" indel 11) >= 0.95)}'"
done

echo; echo "== calls against the truth (testA alone)";  cut -f3-12 "$TEST/truth_vs_testA.tsv" | pretty
echo; echo "== calls against the truth (testB from the joint VCF)";  cut -f3-12 "$TEST/truth_vs_testB_joint.tsv" | pretty
echo; echo "== PairHMM and Smith-Waterman code used by GATK"; cat "$OUT/logs/testA/gatk_native_code.txt"
grep -q 'AVX-512' "$OUT/logs/testA/gatk_native_code.txt" || echo "  NOTE: AVX-512 was not used on this node ($(hostname)); the pipeline still works but HaplotypeCaller is slower."
echo; echo "== timing"; bash "$S/timing_report.sh" "$OUT" | pretty
echo
if [ $FAIL -eq 0 ]; then echo "SELF-TEST PASSED   (output in $TEST; safe to delete)"; else echo "SELF-TEST FAILED   (see the FAIL lines above; logs in $TEST)"; exit 1; fi
