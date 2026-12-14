# gatk-test-code

Paired FASTQ to gVCF with bwa-mem2 and GATK HaplotypeCaller on the SCINet Ceres cluster: one sample per node,
with a timing table for every step so the run can be benchmarked against another pipeline such as Sentieon.

This is the alignment and variant-calling core of the pipeline Carson Andorf ran on Ceres for maize (489 lines),
soybean (1,160 accessions) and sugar beet, with the project-specific parts removed and the paths moved into one
configuration file.

**Status: the self-test passes off-cluster with the Ceres software versions, but the package has not yet been
run on Ceres itself.** See [Test status](#test-status). Run `test/run_test.sh` first.

## Contents

1. [What it does](#what-it-does)
2. [Before you start](#before-you-start)
3. [Step by step](#step-by-step)
4. [Configuration reference](#configuration-reference)
5. [How the main script works](#how-the-main-script-works)
6. [The settings that matter for speed](#the-settings-that-matter-for-speed)
7. [Resources: CPUs, memory, time, disk](#resources-cpus-memory-time-disk)
8. [Settings used for maize, soybean and sugar beet](#settings-used-for-maize-soybean-and-sugar-beet)
9. [Output files](#output-files)
10. [Benchmarking against Sentieon](#benchmarking-against-sentieon)
11. [Troubleshooting](#troubleshooting)
12. [Differences from the production scripts](#differences-from-the-production-scripts)
13. [Software](#software)
14. [Test status](#test-status)

## What it does

```
FASTQ pairs ──(fastp, optional)── bwa-mem2 ── fixmate ── sort ──(merge)── markdup ──► sample.md.bam
sample.md.bam ── HaplotypeCaller -ERC GVCF, one region per CPU ── GatherVcfs ──► sample.g.vcf.gz
sample.g.vcf.gz ── GenotypeGVCFs ──► name.vcf.gz ── compare with another caller's VCF
```

| File | What it does |
|---|---|
| `config.sh` | The only file to edit: reference, output folder, contigs, chunk size, modules. |
| `scripts/00_prepare_reference.sh` | `samtools faidx`, `gatk CreateSequenceDictionary`, `bwa-mem2 index`. Once per reference. |
| `scripts/01_fastq_to_gvcf.sh` | One sample: FASTQ to duplicate-marked BAM to gVCF. The main script. |
| `scripts/02_gvcf_to_vcf.sh` | `GenotypeGVCFs` on one gVCF, or joint genotypes for a handful of gVCFs. |
| `scripts/03_compare_vcfs.sh` | Genotype agreement between two VCFs for one sample (GATK against Sentieon, for example). |
| `scripts/compare_genotypes.py` | The counting behind `03`. Not run directly. |
| `scripts/submit_samples.sh` | Submits one `01` job per sample in a sample sheet. `DRY_RUN=1` prints the commands only. |
| `scripts/timing_report.sh` | One line per sample: wall hours, CPU-hours, alignment and HaplotypeCaller time. |
| `scripts/common.sh` | Housekeeping shared by the scripts (read config, load modules, time steps). No pipeline logic. |
| `test/run_test.sh` | Self-test on simulated data with known variants. Ends with PASSED or FAILED. |
| `test/make_test_data.py` | Makes the simulated reference, reads and truth VCFs for the self-test. |
| `samples.example.tsv` | Example sample sheet. |

## Before you start

- A Ceres account and the name of a Slurm account (your SCINet project) to charge jobs to. It is written
  `<account>` below. On Ceres every job has to name one with `-A`.
- A reference genome as an uncompressed FASTA file, in a folder you can write to (the indexes are written
  next to it).
- Paired-end FASTQ files (gzip is fine), with full paths.
- An output folder with enough room; see [disk](#disk).

Nothing needs installing. The scripts load Ceres modules (listed in `config.sh`) and use the system `python3`.

## Step by step

### 1. Get the code

```bash
git clone https://github.com/andorfc/gatk-test-code.git
cd gatk-test-code
```

Run every `sbatch` command below from this folder. Slurm copies a submitted script to its own spool folder,
and the scripts find `config.sh` and each other through the folder the job was submitted from.

### 2. Run the self-test

```bash
sbatch -A <account> test/run_test.sh
```

It needs no input and no edits: it simulates a 280 kb reference and two samples with known SNPs and indels,
runs all four pipeline scripts on them, and checks the results. It asks for 8 CPUs, 48 GB and 30 minutes and
finishes in a few minutes. Add `--qos=debug` to start sooner. When the job ends:

```bash
tail -1 gatk_selftest.<jobid>.out        # SELF-TEST PASSED   (or FAILED)
```

The full output lists each check, like this:

```
== checks
  ok    testA: status is DONE
  ok    testA: BAM passes samtools quickcheck
  ok    testA: every input read is in the BAM
  ok    testA: more than 99% of reads mapped
  ok    testA: gVCF is indexed
  ok    testA: gVCF covers the whole genome (280000 of 280000 bp)
  ok    testA: GATK used the native PairHMM
  ok    testA: timing table written
  ...
  ok    truth_vs_testA: SNPs found >= 99%
  ok    truth_vs_testA: SNP calls true >= 99%
  ok    truth_vs_testA: indels found >= 95%
  ...
== PairHMM and Smith-Waterman code used by GATK
      8 IntelPairHmm - Using CPU-supported AVX-512 instructions
      8 IntelSmithWaterman - Using CPU-supported AVX-512 instructions

SELF-TEST PASSED   (output in .../selftest_out; safe to delete)
```

What the test covers: module loading, reference indexing, a sample with two FASTQ pairs (merge), a sample with
one pair, splitting HaplotypeCaller into regions and joining them again, single-sample and joint genotyping,
and the VCF comparison. If a check fails, the logs are in `selftest_out/`.

### 3. Edit `config.sh`

Two lines are required:

```bash
REF=/project/your_project/ref/genome.fa          # your reference FASTA
OUT=/90daydata/your_project/$USER/gatk_gvcf      # where results, logs and scratch files go
```

Everything else has a working default. All settings are described in
[Configuration reference](#configuration-reference).

### 4. Index the reference (once)

```bash
sbatch -A <account> scripts/00_prepare_reference.sh
```

Writes `genome.fa.fai`, `genome.dict` and the bwa-mem2 index next to the FASTA. Indexes that already exist are
left alone. `bwa-mem2 index` needs roughly 28 GB of memory per Gb of genome; the script asks for 96 GB, which
covers maize. For a larger genome add `--mem=...` to the `sbatch` command.

### 5. Run one sample

```bash
sbatch -A <account> scripts/01_fastq_to_gvcf.sh B73 /path/B73_R1.fastq.gz /path/B73_R2.fastq.gz
```

The first argument is the sample name: it becomes the `SM` tag in the BAM, the sample column in the gVCF and the
name of the output folder. Use letters, digits, `_`, `.` and `-` only.

A sample sequenced on several lanes or runs: list every pair. Each pair gets its own read group, and the pairs
are merged before duplicates are marked.

```bash
sbatch -A <account> scripts/01_fastq_to_gvcf.sh B73 \
    /path/B73_L1_R1.fastq.gz /path/B73_L1_R2.fastq.gz \
    /path/B73_L2_R1.fastq.gz /path/B73_L2_R2.fastq.gz
```

The script asks for one node with 48 CPUs, 288 GB and 1 day. To change that, put the options on the command
line, where they override the `#SBATCH` lines in the script: `sbatch -A <account> -c 32 --mem=192G ...`.
Slurm's own output goes to `fq2gvcf.<jobid>.out` in the folder you submitted from; when the job ends it
finishes with the sample's timing table.

### 6. Run many samples

Make a tab-separated sample sheet with three columns: sample name, R1, R2. A sample with several FASTQ pairs
gets one line per pair. Lines starting with `#` are ignored. See `samples.example.tsv`.

```bash
DRY_RUN=1 scripts/submit_samples.sh samples.tsv -A <account>     # print the sbatch commands, submit nothing
scripts/submit_samples.sh samples.tsv -A <account>               # submit one job per sample
scripts/submit_samples.sh samples.tsv -A <account> -c 32 --mem=192G --time=12:00:00    # with other sbatch options
```

Run it on the login node; it only calls `sbatch`. Samples whose gVCF already exists are skipped, so the same
command can be run again after adding lines to the sheet. Each job writes its Slurm output to
`$OUT/logs/<sample>.<jobid>.out`.

### 7. Check on jobs, and resubmit failures

```bash
squeue -u $USER
cat $OUT/logs/*/status.txt          # RUNNING, DONE, or FAILED with the step it stopped in
```

A job that failed or ran out of time can be resubmitted with exactly the same command. The finished BAM is
reused, and so is every HaplotypeCaller region that finished; only the missing regions are run. A sample that
is already done is not run again (delete its gVCF to force that).

### 8. Timing report

```bash
scripts/timing_report.sh
```

```
sample  cpus  node               wall_hours  cpu_hours  allocated_core_hours  align_wall_h  haplotypecaller_wall_h  pairhmm
B73     48    ceres20-compute-12 ...
```

- `wall_hours`: sum of the wall time of every step.
- `cpu_hours`: user + system CPU time of every step, as measured by GNU `time`.
- `allocated_core_hours`: wall hours x CPUs, which is what the job occupied on the node.
- `pairhmm`: `AVX-512` when GATK used the AVX-512 PairHMM.

It also writes `$OUT/timing_all_steps.tsv` with every step of every sample. Each sample's own table is
`$OUT/logs/<sample>/timing.tsv`:

```
step             wall_seconds  cpu_seconds  cpu_hours  peak_memory_gb_largest_process
align_1          ...
markdup          ...
index            ...
flagstat         ...
haplotypecaller  ...
gather           ...
index_gvcf       ...
TOTAL            ...
```

Peak memory is that of the largest single process in the step, not the sum over the processes running at the
same time. For the job's total memory use, ask Slurm: `sacct -j <jobid> -o JobID,Elapsed,MaxRSS,TotalCPU`.

### 9. gVCF to VCF

```bash
sbatch -A <account> scripts/02_gvcf_to_vcf.sh B73 $OUT/results/B73/B73.g.vcf.gz
```

Runs `GenotypeGVCFs` region by region in parallel and writes `$OUT/vcf/B73.vcf.gz`. The first argument is
the name of the output file. With several gVCFs it makes joint genotypes:

```bash
sbatch -A <account> scripts/02_gvcf_to_vcf.sh cohort1 $OUT/results/B73/B73.g.vcf.gz $OUT/results/Mo17/Mo17.g.vcf.gz
```

The joint path uses `CombineGVCFs` and is meant for a handful of samples. For hundreds, use
`GenomicsDBImport`, which is not part of this package. The VCF is unfiltered.

### 10. Compare two VCFs

```bash
scripts/03_compare_vcfs.sh $OUT/vcf/B73.vcf.gz /path/sentieon_B73.vcf.gz > B73_gatk_vs_sentieon.tsv
```

Optional third and fourth arguments name the sample in the first and second file (default: the first sample of
each). `REGION=chr10 scripts/03_compare_vcfs.sh ...` limits the comparison to one region and needs indexed
VCFs. It uses two CPUs and can be run in an interactive session (`salloc`), not on the login node for
whole-genome files.

Both files are first normalized with `bcftools norm` (indels left-aligned, one ALT allele per line), so a
variant is not counted as different because two callers write it differently. A variant is a site where the
sample carries the ALT allele. The output has one row each for all variants, SNPs and indels:

| Column | Meaning |
|---|---|
| `A_variants`, `B_variants` | variants in each file |
| `shared` | same position, REF and ALT in both |
| `A_only`, `B_only` | in one file and not the other |
| `same_genotype` | shared variants with the same genotype |
| `frac_of_A_found_in_B` | shared / A_variants |
| `frac_of_B_found_in_A` | shared / B_variants |
| `genotype_agreement` | same_genotype / shared |
| `frac_identical` | same_genotype / (shared + A_only + B_only) |
| `A_het`, `B_het` | heterozygous variants in each file |

## Configuration reference

All settings are in `config.sh`. To keep several configurations (two references, say), copy the file and
point to the copy: `CONFIG=/path/soy_config.sh sbatch -A <account> scripts/01_fastq_to_gvcf.sh ...`,
or `CONFIG=/path/soy_config.sh scripts/submit_samples.sh ...`.

| Setting | Default | Meaning |
|---|---|---|
| `REF` | (required) | Reference FASTA, uncompressed. Indexes are written next to it. |
| `OUT` | (required) | Output folder: `results/`, `logs/`, `vcf/`, `work/` are created inside. |
| `CHROMS` | `""` | Contigs to call, separated by spaces. Empty means every contig in the reference. Reads are always aligned to the whole reference; this only limits HaplotypeCaller and GenotypeGVCFs. |
| `CHUNK_BP` | `5000000` | Size of the regions HaplotypeCaller is split into. See [speed](#the-settings-that-matter-for-speed). |
| `MODULES` | Ceres modules | Modules loaded at the start of every script. |
| `FASTP` | `""` | Full path to a `fastp` program. Set it to trim reads (fastp default settings) before alignment; empty aligns the FASTQ as given. |
| `MOSDEPTH` | `""` | Full path to a `mosdepth` program. Set it to also write a depth summary to the log folder. |
| `HC_JAVA_MEM` | `4g` | Java heap of each HaplotypeCaller process. There is one process per CPU. |
| `JOINT_JAVA_MEM` | `4g` | Java heap of each GenotypeGVCFs or CombineGVCFs process. Raise it for many samples. |
| `SORT_MEM` | `3G` | Memory per `samtools sort` thread (8 threads on 24 or more CPUs, otherwise 2). |
| `WORK_BASE` | `$OUT/work` | Scratch folder. On shared storage a resubmitted job can resume; on node-local disk (`$TMPDIR`) it cannot. |
| `KEEP_BAM` | `1` | `0` deletes the BAM once the gVCF is written. |

## How the main script works

`scripts/01_fastq_to_gvcf.sh`, in the order it runs. `NT` is the number of CPUs Slurm gave the job.

1. **Align each FASTQ pair.**

   ```bash
   bwa-mem2 mem -K 100000000 -t $NT -R "@RG\tID:<sample>.<n>\tSM:<sample>\tLB:<sample>\tPL:ILLUMINA\tPU:<sample>.<n>" $REF R1 R2 \
     | samtools fixmate -@ 4 -m -u - - \
     | samtools sort -@ 8 -m 3G -o lane<n>.bam -
   ```

   These are the thread counts on 24 or more CPUs; below that fixmate gets 1 and sort 2. With `FASTP` set,
   `fastp -i R1 -I R2 --stdout -w 8` is piped into `bwa-mem2 mem -p` and bwa-mem2 gets 12 fewer threads.

2. **Merge, mark duplicates, index.** `samtools merge` (only with more than one pair), then
   `samtools markdup -@ 16`, `samtools index`, `samtools flagstat`.

3. **HaplotypeCaller, one process per region.** The contigs in `CHROMS` are cut into `CHUNK_BP` regions
   (`logs/<sample>/chunks.txt`) and GNU `parallel -j $NT` runs, for each region:

   ```bash
   gatk --java-options "-Xmx4g -XX:ParallelGCThreads=1" HaplotypeCaller \
       -R $REF -I <sample>.md.bam -L <contig:start-end> -ERC GVCF \
       --native-pair-hmm-threads 1 \
       --pair-hmm-implementation AVX_LOGLESS_CACHING_OMP \
       --smith-waterman FASTEST_AVAILABLE \
       -O chunk_<number>.g.vcf.gz
   ```

   Each region file is written under a temporary name and renamed when complete, so an interrupted region is
   never mistaken for a finished one.

4. **Join the regions.** `gatk GatherVcfs` in genome order, then `gatk IndexFeatureFile`.

5. **Write the timing table** and delete the scratch folder.

Every step is run through `/usr/bin/time -v`, which is where the timing table comes from.

## The settings that matter for speed

These are the settings behind the benchmark numbers below.

1. **One HaplotypeCaller per CPU.** HaplotypeCaller does not make good use of many threads, so the genome is cut
   into regions and one single-threaded process runs per CPU. Regions much smaller than the genome divided by
   the CPU count keep all CPUs busy to the end: the maize runs used 5 Mb, the soybean runs 2 Mb (the script
   comment there: a shorter tail than 5 Mb).
2. **Native AVX-512 PairHMM and Smith-Waterman.** `--pair-hmm-implementation AVX_LOGLESS_CACHING_OMP` and
   `--smith-waterman FASTEST_AVAILABLE` make GATK use the Intel native code, with AVX-512 where the CPU has it,
   instead of Java. `--native-pair-hmm-threads 1` and `-XX:ParallelGCThreads=1` keep each process on one
   CPU. After a run, `logs/<sample>/gatk_native_code.txt` shows what GATK used; both lines should say
   `Using CPU-supported AVX-512 instructions`.
3. **bwa-mem2 with a fixed batch size**, `-K 100000000`, so the alignment does not depend on the thread count,
   piped straight into `fixmate` and `sort` with no intermediate SAM file.

The SCINet Ceres page lists the `AVX512` feature for all four node types (Intel Cascade Lake and AMD EPYC),
and the job scripts ask for it with `--constraint=AVX512`. If `gatk_native_code.txt` does not report AVX-512 on
some node type, restrict the job to the others, for example `sbatch --constraint=INTEL ...`.

## Resources: CPUs, memory, time, disk

### What Carson's runs took on Ceres

| | Per sample | Notes |
|---|---|---|
| Maize benchmark sample, B73 v5 | about 3 h on one 48-CPU node, about 116 CPU-hours | bwa-mem2 1 h 10 min, HaplotypeCaller 1 h 23 min. About 7 h before these settings. |
| Maize, typical 23x line (about 50 Gbp) | 160 to 180 CPU-hours | 1 h for low-depth lines to about 16 h for the deepest |
| Soybean, typical 30 Gbp accession, 1.0 Gb genome | 45 to 48 CPU-hours, all steps | about 1.5 CPU-hours per Gbp; estimated 2 to 3 h on 32 CPUs |

Those runs capped depth at 30x before alignment. This package does not, so a very deep sample takes
proportionally longer.

### Memory

Ask for about 6 GB per CPU: each HaplotypeCaller process has a 4 GB Java heap plus overhead, and during
alignment `samtools sort` takes 8 x 3 GB on top of the bwa-mem2 index. The defaults follow that rule:

| CPUs | `--mem` |
|---|---|
| 48 (default) | 288G |
| 32 | 192G |
| 96 | 576G |

The 6 GB per CPU figure is a sizing rule, not a measurement from the production runs. After the first real
sample, check `sacct -j <jobid> -o MaxRSS` and adjust.

### Time

The scripts ask for 1 day for a sample. The default limit on the `ceres` partition is 2 hours when no time is
given, so keep a `--time`. If a job does run out of time, resubmit it; it resumes.

### Disk

- Final files: for the 489 maize lines, BAMs and gVCFs together came to about 11 TB, a little over 20 GB per
  line on average.
- While a sample is running, the scratch folder holds the sorted BAM of each FASTQ pair, the merged BAM if
  there are several pairs, and the per-region gVCFs. Allow roughly two to three times the final BAM size. The scratch
  folder is deleted when the sample finishes.

## Settings used for maize, soybean and sugar beet

| | Maize | Soybean | Sugar beet |
|---|---|---|---|
| Reference | Zm-B73-REFERENCE-NAM-5.0 | Wm82 gnm6 | EL10.2 |
| `CHROMS` | `chr1` to `chr10` | `glyma.Wm82.gnm6.Gm01` to `Gm20` | alignment only in production |
| `CHUNK_BP` | 5000000 | 2000000 | no production value |
| CPUs per sample | 48 | 32 | 48 |
| Production script | `sample_mdb_v2.sh` | `p2_sample_v3.sh` | `bv_align_sample_v3.sh` |

The sugar beet samples were aligned with the same recipe (fastp piped into bwa-mem2, fixmate, sort, markdup).
Most of them are pooled samples and were genotyped with different code, not with the HaplotypeCaller step here.

## Output files

```
$OUT/results/<sample>/<sample>.g.vcf.gz (+ .tbi)     the gVCF
$OUT/results/<sample>/<sample>.md.bam (+ .bai)       duplicate-marked BAM (KEEP_BAM=0 deletes it)
$OUT/vcf/<name>.vcf.gz (+ .tbi)                      from scripts/02_gvcf_to_vcf.sh

$OUT/logs/<sample>/status.txt                        RUNNING, DONE or FAILED with the step that failed
$OUT/logs/<sample>/timing.tsv                        per step: wall seconds, CPU seconds, CPU-hours, peak memory
$OUT/logs/<sample>/steps.log                         start and end time of every step
$OUT/logs/<sample>/job_info.txt                      node, CPU model, CPU count, job id, software versions
$OUT/logs/<sample>/gatk_native_code.txt              PairHMM and Smith-Waterman code GATK used
$OUT/logs/<sample>/flagstat.txt                      samtools flagstat of the final BAM
$OUT/logs/<sample>/markdup_stats.txt                 duplicate counts
$OUT/logs/<sample>/bwamem2_<n>.log                   bwa-mem2 log of FASTQ pair n
$OUT/logs/<sample>/chunks.txt, hc_joblog.tsv         the regions, and GNU parallel's record of each one
$OUT/logs/<sample>/hc_FAILED_chunk_<n>.log           only if a HaplotypeCaller region failed: its GATK log
$OUT/logs/<sample>.<jobid>.out                       Slurm output, for jobs sent by submit_samples.sh
$OUT/timing_all_steps.tsv                            every step of every sample (written by timing_report.sh)
```

## Benchmarking against Sentieon

- Give both pipelines the same FASTQ files, the same reference, the same node type and the same number of
  CPUs. Ceres has several node generations; pin one for both, for example `--constraint=CERES20`.
  `job_info.txt` records the node and CPU model of every run.
- Decide what to count. `timing_report.sh` gives wall hours, CPU-hours actually used, and allocated core-hours
  (wall x CPUs). A tool that leaves CPUs idle looks better on CPU-hours than on allocated core-hours.
- Keep trimming the same. With `FASTP` empty this pipeline aligns the FASTQ as given.
- To separate the aligner from the caller, also give the BAM from this pipeline (`<sample>.md.bam`) to the
  Sentieon caller.
- Compare like with like: raw calls with raw calls, or filtered with filtered. `02_gvcf_to_vcf.sh` writes
  unfiltered calls.
- Do not expect 100% agreement. As a baseline, two GATK runs of the same maize reads that differed only in the
  speed settings (pipeline v1 against v2, chromosome 10) had identical genotypes at 99.93% of variant sites for
  one line and 99.48% for another.

## Troubleshooting

| What you see | What to do |
|---|---|
| `ERROR: 'module load ...' failed` | A module name or version changed. Find the current one with `module spider gatk` (and so on) and edit `MODULES` in `config.sh`. |
| `ERROR: run this from the top folder of the repository` or `configuration file not found` | `cd` to the repository folder before `sbatch`. |
| `ERROR: missing ... run scripts/00_prepare_reference.sh first` | The reference is not indexed, or `REF` in `config.sh` is wrong. |
| `ERROR: no regions to process` | A name in `CHROMS` is not in the reference. Compare with the first column of `<REF>.fai`. |
| `samtools sort: couldn't allocate memory for bam_mem` | The job has less memory than sort threads x `SORT_MEM` (8 x 3 GB on 24 or more CPUs). Ask for more memory or lower `SORT_MEM`. |
| Job killed for memory during HaplotypeCaller | Ask for more memory per CPU (`--mem`), or fewer CPUs with the same memory. |
| A HaplotypeCaller region fails | Its GATK log is copied to `logs/<sample>/hc_FAILED_chunk_<n>.log`. If it is a Java heap error, raise `HC_JAVA_MEM` and the job's `--mem`, then resubmit. |
| `status.txt` says RUNNING but the job is gone | The job was killed (time limit or memory) before it could update the file. `sacct -j <jobid>` has the reason. Resubmit with the same command. |
| `gatk_native_code.txt` does not say AVX-512 | The node's CPU did not offer it to GATK. Results are the same, only slower. Restrict the node type, for example `--constraint=INTEL`. |
| `sbatch` rejects `--constraint=AVX512` | The node feature names changed. See them with `sinfo -o "%N %f"` and edit the `#SBATCH --constraint` line. |
| The self-test fails | The FAIL lines say which check. The logs of each step are in `selftest_out/` (`testA.log`, `testB.log`, `vcf_*.log`, `run/logs/`). |

## Differences from the production scripts

The commands and parameters of the alignment and HaplotypeCaller steps are those of `sample_mdb_v2.sh` (maize),
`p2_sample_v3.sh` (soybean) and `bv_align_sample_v3.sh` (sugar beet alignment).

Left out, because they belong to those projects:

- SRA download and `fasterq-dump`
- the 30x depth cap (`samtools view --subsample` before alignment)
- the SoySNP50K identity check
- genotyping at known sites with `bcftools mpileup | bcftools call -C alleles`
- conversion to CRAM, and deleting the inputs afterwards
- the sugar beet pool genotyping

Changed for general use:

- paths and module names are in `config.sh`
- read groups are built from the sample name (`ID:<sample>.<pair number>`, `SM:<sample>`); production used the
  SRA run, BioSample and platform
- region files are numbered, written under a temporary name and renamed when complete
- `GatherVcfs` reads the region files from a list file
- fastp is optional and off by default; production used fastp 0.24.3 with default settings

New in this package, not taken from the production scripts: the multi-sample path of `02_gvcf_to_vcf.sh`
(`CombineGVCFs`), the `bcftools norm` step of `03_compare_vcfs.sh`, the launcher, the timing report and the
self-test.

## Software

Ceres modules, as used in production:

```
samtools/1.17  bwa_mem2/2.2.1_7aa5ff6  gatk/4.4.0.0  parallel/20230222  bcftools/1.20
```

Python 3 (standard library only) is needed for the VCF comparison and the self-test. fastp and mosdepth are
optional and are not Ceres modules in this configuration; give the path to your own copy (a conda environment,
for example). Without a module system (a conda environment, another cluster) the scripts use whatever is on
the `PATH`.

## Test status

Tested 2026-12-13 on a Linux x86-64 machine with AVX-512 and 2 CPUs, with bwa-mem2 2.2.1, samtools 1.17,
bcftools 1.20 and GATK 4.4.0.0 installed from conda:

- the self-test passed all 28 checks: every simulated SNP and indel recovered in both samples with no false
  calls, gVCFs complete across region boundaries, AVX-512 PairHMM and Smith-Waterman in use;
- a job killed during HaplotypeCaller and resubmitted reused the finished regions and gave a gVCF identical
  to an uninterrupted run;
- the script ran correctly when started the way Slurm starts it (copied to another folder, run from the
  repository folder), with the fastp and mosdepth options on and a contig subset;
- the launcher's dry run, and the error messages for a truncated FASTQ, wrong arguments and a missing
  reference.

**Not yet run on Ceres.** Untested there: `module load` with the names in `config.sh`, the `#SBATCH` lines,
and memory use at real genome size. Run `test/run_test.sh` first, then one real sample, and check its memory
with `sacct` before launching many.
