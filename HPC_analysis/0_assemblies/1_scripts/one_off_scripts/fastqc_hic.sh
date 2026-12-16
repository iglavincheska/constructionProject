#!/usr/bin/env bash
#SBATCH --job-name=hic_fastqc
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2G
#SBATCH --output=logs/fastqc_%A_%a.out
#SBATCH --error=logs/fastqc_%A_%a.err
#
# FastQC on Hi-C FASTQ files, one file per array task.
#
# Usage:
#   1) build the file list:   bash 06_fastqc_hic.sh --make-list <dir> [<dir> ...]
#   2) submit:                sbatch --array=1-$(wc -l < fastq_list.txt) 06_fastqc_hic.sh
#   3) summarise counts:      bash 06_fastqc_hic.sh --summary
#
# Counting reads is the point here, so each report's "Total Sequences" is
# pulled out of the FastQC zip and collected in read_counts.tsv.

set -euo pipefail

# ---------------------------------------------------------------- settings --
OUT="${OUT:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis}"
QC_DIR="${OUT}/qc/fastqc_hic"
LIST="fastqc_list.txt"
COUNTS="${QC_DIR}/read_counts.tsv"
source /cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts/00_config.sh

# ------------------------------------------------------------ helper modes --
# Build the list of FASTQ files to process. Pass one or more directories;
# they are searched recursively, so the customer_delivery_dir layout is fine.
if [[ "${1:-}" == "--make-list" ]]; then
  shift
  [[ $# -ge 1 ]] || { echo "need at least one directory" >&2; exit 1; }
  mkdir -p "$(dirname "$LIST")"
  find "$@" -name "*.fastq.gz" -o -name "*.fq.gz" | sort > "$LIST"
  echo "wrote $(wc -l < "$LIST") paths to $LIST"
  cat "$LIST"
  exit 0
fi

# Collect Total Sequences from every FastQC report into one table.
if [[ "${1:-}" == "--summary" ]]; then
  printf 'file\ttotal_sequences\tflagged\n' > "$COUNTS"
  for z in "$QC_DIR"/*_fastqc.zip; do
    [[ -e "$z" ]] || { echo "no FastQC zips in $QC_DIR" >&2; exit 1; }
    base=$(basename "$z" _fastqc.zip)
    n=$(unzip -p "$z" "${base}_fastqc/fastqc_data.txt" \
          | awk -F'\t' '$1=="Total Sequences"{print $2}')
    # FastQC does not fail on a truncated file; this flags obvious trouble.
    warn=$(unzip -p "$z" "${base}_fastqc/fastqc_data.txt" \
          | awk -F'\t' '/^>>/ && $3=="fail"{printf "%s;", $1}' | tr -d '>')
    printf '%s\t%s\t%s\n' "$base" "$n" "${warn:-none}" >> "$COUNTS"
  done
  column -t -s$'\t' "$COUNTS"
  echo
  echo "R1/R2 pairs must match. Differing counts mean a truncated or mismatched file."
  exit 0
fi

# ------------------------------------------------------------- array task ---
[[ -n "${SLURM_ARRAY_TASK_ID:-}" ]] || {
  echo "run with sbatch --array=..., or use --make-list / --summary" >&2; exit 1; }
[[ -s "$LIST" ]] || { echo "missing or empty $LIST (run --make-list first)" >&2; exit 1; }

FQ=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[[ -n "$FQ" && -e "$FQ" ]] || { echo "no file at line ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; }

module load stack; source "${GDC_STACK}"; module load ${QC_MODULES}
fastqc --version

mkdir -p "$QC_DIR"
base=$(basename "$FQ" .gz); base=${base%.fastq}; base=${base%.fq}

if [[ -e "$QC_DIR/${base}_fastqc.zip" ]]; then
  echo "skip $base (report exists)"
  exit 0
fi

# Integrity check before FastQC: a truncated gzip gives a partial report
# rather than an error, which is how a short file slips through unnoticed.
if ! gzip -t "$FQ" 2>/dev/null; then
  echo "FAIL gzip -t: $FQ is truncated or corrupt" >&2
  exit 1
fi

# One file per FastQC call, as in the RNA-seq script: with several files and
# -t > 1, that FastQC build analysed one mate twice and skipped the other.
fastqc -t "${SLURM_CPUS_PER_TASK:-2}" -o "$QC_DIR" "$FQ"

[[ -e "$QC_DIR/${base}_fastqc.zip" ]] || {
  echo "expected report missing for $base" >&2; exit 1; }

n=$(unzip -p "$QC_DIR/${base}_fastqc.zip" "${base}_fastqc/fastqc_data.txt" \
      | awk -F'\t' '$1=="Total Sequences"{print $2}')
echo "done $base: ${n} reads"