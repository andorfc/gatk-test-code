#!/usr/bin/env python3
"""Make a tiny, fully known data set for the self-test (standard library only, a few seconds).

  ref.fa                       three contigs, 280 kb in total, random sequence
  testA_L1_R1/R2.fastq.gz      sample testA, lane 1 }  two lanes, to exercise the merge step;
  testA_L2_R1/R2.fastq.gz      sample testA, lane 2 }  30x in total
  testB_R1/R2.fastq.gz         sample testB, 20x
  truth_testA.vcf, truth_testB.vcf   the SNPs and indels that were put into each sample

Both samples are diploid. Each carries a random subset of about 700 candidate variants (85% SNPs, the rest
1-8 bp insertions and deletions), 70% of them homozygous. Reads are 2 x 150 bp with about 0.1% base errors,
and base quality 30 to match.

Usage: make_test_data.py <output folder>
"""
import gzip
import os
import random
import sys

CONTIGS = [("chr1", 150000), ("chr2", 100000), ("ctg3", 30000)]
READ_LEN, FRAG_MEAN, FRAG_SD, ERROR_RATE = 150, 400, 40, 0.001   # error rate matches the Q30 written to the FASTQ
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def candidate_variants(rng, seq):
    """Candidate (position0, ref, alt) about every 400 bp, never closer than 60 bp to each other or the ends."""
    out, pos = [], 300
    while pos < len(seq) - 300:
        kind = rng.random()
        if kind < 0.85:                                         # SNP
            ref = seq[pos]
            out.append((pos, ref, rng.choice([b for b in "ACGT" if b != ref])))
        elif kind < 0.93:                                       # deletion of 1-8 bp after the anchor base
            n = rng.randint(1, 8)
            out.append((pos, seq[pos:pos + 1 + n], seq[pos]))
        else:                                                   # insertion of 1-8 bp after the anchor base
            n = rng.randint(1, 8)
            out.append((pos, seq[pos], seq[pos] + "".join(rng.choice("ACGT") for _ in range(n))))
        pos += rng.randint(200, 600)
    return out


def apply_variants(seq, variants):
    parts, last = [], 0
    for pos, ref, alt in variants:
        parts.append(seq[last:pos]); parts.append(alt); last = pos + len(ref)
    parts.append(seq[last:])
    return "".join(parts)


def add_errors(rng, read):
    while rng.random() < READ_LEN * ERROR_RATE:
        i = rng.randrange(len(read))
        read = read[:i] + rng.choice([b for b in "ACGT" if b != read[i]]) + read[i + 1:]
    return read


def write_reads(rng, haplotypes, depth, prefix, sample):
    """haplotypes: {contig: (hap1, hap2)}. Writes prefix_R1.fastq.gz and prefix_R2.fastq.gz; returns the pair count."""
    qual, n = "?" * READ_LEN, 0
    with gzip.open(prefix + "_R1.fastq.gz", "wt", compresslevel=3) as f1, \
         gzip.open(prefix + "_R2.fastq.gz", "wt", compresslevel=3) as f2:
        for contig, haps in haplotypes.items():
            pairs = int(len(haps[0]) * depth / (2 * READ_LEN))
            for _ in range(pairs):
                hap = haps[rng.randrange(2)]
                frag_len = max(READ_LEN + 20, min(700, int(rng.gauss(FRAG_MEAN, FRAG_SD))))
                start = rng.randrange(0, len(hap) - frag_len)
                frag = hap[start:start + frag_len]
                if rng.random() < 0.5:
                    frag = frag.translate(COMPLEMENT)[::-1]
                r1 = add_errors(rng, frag[:READ_LEN])
                r2 = add_errors(rng, frag[-READ_LEN:].translate(COMPLEMENT)[::-1])
                n += 1
                name = "@%s.%s.%d" % (sample, os.path.basename(prefix), n)
                f1.write("%s/1\n%s\n+\n%s\n" % (name, r1, qual))
                f2.write("%s/2\n%s\n+\n%s\n" % (name, r2, qual))
    return n


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    rng = random.Random(20261213)
    genome = {name: "".join(rng.choice("ACGT") for _ in range(length)) for name, length in CONTIGS}
    with open(os.path.join(out, "ref.fa"), "w") as fa:
        for name, seq in genome.items():
            fa.write(">%s\n" % name)
            for i in range(0, len(seq), 60):
                fa.write(seq[i:i + 60] + "\n")
    candidates = {name: candidate_variants(rng, seq) for name, seq in genome.items()}

    for sample, lanes in (("testA", [("testA_L1", 15), ("testA_L2", 15)]), ("testB", [("testB", 20)])):
        haplotypes, truth = {}, []
        for name, seq in genome.items():
            hap_variants = ([], [])
            for pos, ref, alt in candidates[name]:
                if rng.random() >= 0.6:
                    continue
                if rng.random() < 0.7:
                    genotype = "1/1"; hap_variants[0].append((pos, ref, alt)); hap_variants[1].append((pos, ref, alt))
                else:
                    genotype = "0/1"; hap_variants[rng.randrange(2)].append((pos, ref, alt))
                truth.append((name, pos + 1, ref, alt, genotype))
            haplotypes[name] = (apply_variants(seq, hap_variants[0]), apply_variants(seq, hap_variants[1]))
        with open(os.path.join(out, "truth_%s.vcf" % sample), "w") as vcf:
            vcf.write("##fileformat=VCFv4.2\n")
            for name, length in CONTIGS:
                vcf.write("##contig=<ID=%s,length=%d>\n" % (name, length))
            vcf.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            vcf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n" % sample)
            for name, pos, ref, alt, genotype in truth:
                vcf.write("%s\t%d\t.\t%s\t%s\t.\tPASS\t.\tGT\t%s\n" % (name, pos, ref, alt, genotype))
        pairs = sum(write_reads(rng, haplotypes, depth, os.path.join(out, prefix), sample) for prefix, depth in lanes)
        with open(os.path.join(out, "read_pairs_%s.txt" % sample), "w") as fh:
            fh.write("%d\n" % pairs)
        print("%s: %d variants, %d read pairs" % (sample, len(truth), pairs))


if __name__ == "__main__":
    main()
