#!/bin/bash
# common.sh -- housekeeping shared by every script: read the configuration, load the software,
# time each step. The pipeline commands themselves are in the numbered scripts, not here.

# ---- configuration -------------------------------------------------------------------------------
CONFIG=${CONFIG:-$PIPE_DIR/config.sh}
[ -f "$CONFIG" ] || { echo "ERROR: configuration file not found: $CONFIG" >&2; exit 2; }
# shellcheck source=/dev/null
source "$CONFIG"
NT=${SLURM_CPUS_PER_TASK:-$(nproc)}          # CPUs this job may use
export SHELL=/bin/bash                       # GNU parallel must run our bash functions with bash

# ---- software --------------------------------------------------------------------------------------
# On Ceres this loads the modules named in the configuration. Where there is no module system
# (a conda environment, another cluster) the programs only have to be on the PATH already.
load_software() {
  if [ -n "$MODULES" ] && type module > /dev/null 2>&1; then
    # shellcheck disable=SC2086
    module load $MODULES || { echo "ERROR: 'module load $MODULES' failed. Check the names with 'module spider'." >&2; exit 2; }
  fi
  local tool
  for tool in "$@"; do
    type -P "$tool" > /dev/null || { echo "ERROR: '$tool' is not available. Check MODULES in $CONFIG." >&2; exit 2; }
  done
}

need_reference() {
  local f
  for f in "$REF" "$REF.fai" "${REF%.*}.dict" "$REF.bwt.2bit.64"; do
    [ -s "$f" ] || { echo "ERROR: missing $f -- run scripts/00_prepare_reference.sh first (and check REF in $CONFIG)." >&2; exit 2; }
  done
}

# ---- regions: cut the chosen contigs into CHUNK_BP pieces, one per line, as contig:start-end --------
make_chunks() {  # make_chunks <output file>
  awk -v want=" $CHROMS " -v W="$CHUNK_BP" \
    'want=="  " || index(want, " "$1" ") { for (s=0; s<$2; s+=W) { e=(s+W<$2)?s+W:$2; printf "%s:%d-%d\n", $1, s+1, e } }' \
    "$REF.fai" > "$1"
  [ -s "$1" ] || { echo "ERROR: no regions to process -- do the names in CHROMS match the reference?" >&2; exit 2; }
}

# ---- step timer ----------------------------------------------------------------------------------
# step <name> <command...> runs the command, writes start and end to $LOG/steps.log and, through GNU time,
# its wall time, CPU time and peak memory to $LOG/<name>.time
TIME_BIN=/usr/bin/time; [ -x "$TIME_BIN" ] || TIME_BIN=$(type -P time || true)
step() {
  local name=$1; shift
  echo -e "$(date '+%F %T')\tstart\t$name" >> "$LOG/steps.log"
  if [ -n "$TIME_BIN" ]; then "$TIME_BIN" -v -o "$LOG/$name.time" "$@"; else "$@"; fi
  echo -e "$(date '+%F %T')\tend\t$name" >> "$LOG/steps.log"
}

# write_timing: one row per step from the .time files, in the order the steps ran
write_timing() {
  local name
  echo -e "step\twall_seconds\tcpu_seconds\tcpu_hours\tpeak_memory_gb_largest_process" > "$LOG/timing.tsv"
  awk -F'\t' '$2=="end"{print $3}' "$LOG/steps.log" | awk '!seen[$0]++' | while read -r name; do
    [ -s "$LOG/$name.time" ] || continue
    awk -v n="$name" '
      /User time \(seconds\)/   { u=$NF }
      /System time \(seconds\)/ { s=$NF }
      /Maximum resident set size/ { m=$NF }
      /Elapsed \(wall clock\) time/ { k=split($NF, a, ":"); w=0; for (i=1; i<=k; i++) w=w*60+a[i] }
      END { printf "%s\t%.0f\t%.0f\t%.3f\t%.2f\n", n, w, u+s, (u+s)/3600, m/1048576 }' "$LOG/$name.time"
  done >> "$LOG/timing.tsv"
}

# job_info: where and with what the job ran, for the benchmark record
job_info() {
  {
    echo -e "date\t$(date '+%F %T')"
    echo -e "node\t$(hostname)"
    echo -e "slurm_job\t${SLURM_JOB_ID:-none}"
    echo -e "cpus\t$NT"
    echo -e "cpu_model\t$(awk -F': *' '/model name/{print $2; exit}' /proc/cpuinfo 2>/dev/null)"
    echo -e "cpu_avx512\t$(grep -qw avx512f /proc/cpuinfo 2>/dev/null && echo yes || echo no)"
    echo -e "reference\t$REF"
    echo -e "chunk_bp\t$CHUNK_BP"
    echo -e "samtools\t$(samtools --version 2>/dev/null | head -1)"
    echo -e "bwa_mem2\t$(bwa-mem2 version 2>/dev/null | tail -1)"
    echo -e "gatk\t$(gatk --version 2>/dev/null | grep -m1 'Genome Analysis Toolkit')"
    [ -z "$FASTP" ] || echo -e "fastp\t$("$FASTP" --version 2>&1 | tail -1)"
  } > "$LOG/job_info.txt"
}
