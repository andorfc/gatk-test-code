#!/usr/bin/env python3
"""Compare the genotypes of one sample from two call sets (A and B).

Input: two tab-separated files with contig, position, REF, ALT, genotype (written by 03_compare_vcfs.sh).
A "variant" is a site where the sample carries the ALT allele (0/1 or 1/1); 0/0 and missing are not.

Output columns, for all variants, SNPs only and indels only:
  A_variants, B_variants   variants in each file
  shared                   same position, REF and ALT in both
  A_only, B_only           in one file and not in the other
  same_genotype            shared variants with the same genotype (0/1 against 0/1, 1/1 against 1/1)
  frac_of_A_found_in_B     shared / A_variants   (if A is the truth: recall of B)
  frac_of_B_found_in_A     shared / B_variants   (if A is the truth: precision of B)
  genotype_agreement       same_genotype / shared
  frac_identical           same_genotype / (shared + A_only + B_only)
  A_het, B_het             heterozygous variants in each file
"""
import sys


def read_calls(path):
    calls = {}
    with open(path) as handle:
        for line in handle:
            contig, pos, ref, alt, gt = line.rstrip("\n").split("\t")
            if alt in ("*", ".", "<NON_REF>"):
                continue
            alleles = gt.replace("|", "/").split("/")
            if "1" not in alleles:              # 0/0, ./. : the sample does not carry this allele
                continue
            calls[(contig, pos, ref, alt)] = "/".join(sorted(alleles))
    return calls


def is_snp(key):
    return len(key[2]) == 1 and len(key[3]) == 1


def ratio(a, b):
    return "%.5f" % (a / b) if b else "NA"


def main():
    a_path, b_path, a_name, b_name = sys.argv[1:5]
    a, b = read_calls(a_path), read_calls(b_path)
    print("\t".join(["sample_A", "sample_B", "subset", "A_variants", "B_variants", "shared", "A_only", "B_only",
                     "same_genotype", "frac_of_A_found_in_B", "frac_of_B_found_in_A", "genotype_agreement",
                     "frac_identical", "A_het", "B_het"]))
    subsets = [("all", lambda k: True), ("snp", is_snp), ("indel", lambda k: not is_snp(k))]
    for label, keep in subsets:
        ka = {k for k in a if keep(k)}
        kb = {k for k in b if keep(k)}
        shared = ka & kb
        same = sum(1 for k in shared if a[k] == b[k])
        row = [a_name, b_name, label, len(ka), len(kb), len(shared), len(ka - kb), len(kb - ka), same,
               ratio(len(shared), len(ka)), ratio(len(shared), len(kb)), ratio(same, len(shared)),
               ratio(same, len(ka | kb)),
               sum(1 for k in ka if a[k] == "0/1"), sum(1 for k in kb if b[k] == "0/1")]
        print("\t".join(str(x) for x in row))


if __name__ == "__main__":
    main()
