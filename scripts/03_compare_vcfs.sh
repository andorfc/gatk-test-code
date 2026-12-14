#!/bin/bash
# Step 3: compare the genotypes of one sample in two VCFs -- for example GATK against Sentieon.
#
# Both files are first written the same way (bcftools norm: indels left-aligned, one ALT allele per line),
# so that the same variant is not counted as different only because the two callers print it differently.
# Then every site where at least one file has a non-reference genotype is compared.
#
# Usage:  scripts/03_compare_vcfs.sh <A.vcf.gz> <B.vcf.gz> [<sample name in A> [<sample name in B>]] > comparison.tsv
#         (sample names default to the first sample of each file)
#         REGION=chr10 scripts/03_compare_vcfs.sh ...     limits the comparison to one region (needs indexed VCFs)
# It is quick enough to run in an interactive session; it uses 2 CPUs.
set -eo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd); [ -f "$HERE/scripts/common.sh" ] || HERE=${SLURM_SUBMIT_DIR:-$HERE}
PIPE_DIR=${PIPE_DIR:-$HERE}
# shellcheck source=scripts/common.sh
source "$PIPE_DIR/scripts/common.sh" || { echo "ERROR: run this from the top folder of the repository" >&2; exit 2; }

[ $# -ge 2 ] || { echo "usage: 03_compare_vcfs.sh <A.vcf.gz> <B.vcf.gz> [<sample in A> [<sample in B>]]" >&2; exit 2; }
A=$1; B=$2
load_software bcftools
SA=${3:-$(bcftools query -l "$A" | head -1)}
SB=${4:-$(bcftools query -l "$B" | head -1)}
T=$(mktemp -d "${TMPDIR:-/tmp}/cmpvcf.XXXXXX"); trap 'rm -rf "$T"' EXIT

genotypes() {  # genotypes <vcf> <sample> -> contig, position, REF, ALT, genotype
  bcftools view ${REGION:+-r "$REGION"} -s "$2" -Ou "$1" \
    | bcftools norm -f "$REF" -m -any -Ou 2> "$T/norm.log" \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\n'
}
genotypes "$A" "$SA" > "$T/a.tsv" &
genotypes "$B" "$SB" > "$T/b.tsv"
wait

python3 "$PIPE_DIR/scripts/compare_genotypes.py" "$T/a.tsv" "$T/b.tsv" "$SA" "$SB"
