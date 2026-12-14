#!/bin/bash
# config.sh -- the only file you need to edit. Every script reads it.
# (To keep several configurations, copy this file and run with  CONFIG=/path/to/other_config.sh  set.)

# ---- 1. Reference genome: an uncompressed FASTA. Its indexes are built next to it by scripts/00_prepare_reference.sh
REF=/path/to/reference.fa

# ---- 2. Output folder. Results go to $OUT/results/<sample>/, logs and timings to $OUT/logs/<sample>/
OUT=/90daydata/your_project/$USER/gatk_gvcf

# ---- 3. Which contigs to call, and how finely to cut them up for HaplotypeCaller
CHROMS=""            # contig names separated by spaces; "" = every contig in the reference
CHUNK_BP=5000000     # one HaplotypeCaller process per chunk. Maize runs used 5 Mb, soybean runs 2 Mb.

# ---- 4. Software: Ceres modules, with the versions used for the maize, soybean and sugar beet runs
MODULES="samtools/1.17 bwa_mem2/2.2.1_7aa5ff6 gatk/4.4.0.0 parallel/20230222 bcftools/1.20"
FASTP=""             # full path to a fastp program = trim reads before aligning; "" = align the FASTQ files as given
MOSDEPTH=""          # full path to a mosdepth program = also write a depth summary; "" = skip

# ---- 5. Tuning. These defaults are the benchmarked settings; most people never change them.
HC_JAVA_MEM=4g       # Java heap of each HaplotypeCaller process (there is one per CPU, so ask Slurm for about 6 GB per CPU)
JOINT_JAVA_MEM=4g    # Java heap of each GenotypeGVCFs process in scripts/02_gvcf_to_vcf.sh (raise it for many samples)
SORT_MEM=3G          # memory per samtools sort thread
WORK_BASE="$OUT/work"  # scratch space. Kept here a failed job can be resubmitted and resumes where it stopped.
KEEP_BAM=1           # 1 = keep the duplicate-marked BAM next to the gVCF; 0 = delete it once the gVCF is written
