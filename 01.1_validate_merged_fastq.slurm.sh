#!/bin/bash
#SBATCH --job-name=validate_merged_fastq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=01:00:00
#SBATCH --output=validate_merged_fastq.%j.log

set -euo pipefail

MANIFEST="${MANIFEST:-/cluster/scratch/iglavinchesk/3_PacBio/0_data/postevol_Pacbio/samples_B1/BMK_DATA_20251126184553_1/Data/sampleName_clientId.sanitized copy.txt}"
MERGED="${MERGED:-/cluster/scratch/iglavinchesk/3_PacBio/0_data/postevol_Pacbio/merged_fastq}"
ROOTS="${ROOTS:-/cluster/scratch/iglavinchesk/3_PacBio/0_data/postevol_Pacbio /cluster/scratch/iglavinchesk/3_PacBio/0_data/Data}"

SUMMARY="${MERGED}/validation_summary.tsv"
MISMATCH="${MERGED}/validation_mismatch.tsv"
NOARCHIVE="${MERGED}/validation_noarchive.tsv"
BROKEN_FASTQ="${MERGED}/validation_broken_fastq.tsv"
BROKEN_GZIP="${MERGED}/validation_broken_gzip.tsv"

: > "$MISMATCH"
: > "$NOARCHIVE"
: > "$BROKEN_FASTQ"
: > "$BROKEN_GZIP"

echo -e "section\titem\tstatus\tdetails" > "$SUMMARY"

if [[ ! -s "$MANIFEST" ]]; then
  echo "ERROR: MANIFEST missing or empty: $MANIFEST" >&2
  exit 1
fi
if [[ ! -d "$MERGED" ]]; then
  echo "ERROR: MERGED dir missing: $MERGED" >&2
  exit 1
fi

#echo "=== 1) Merge statuses ==="
#if [[ -s "$MERGED/merge_report.tsv" ]]; then
#  awk -F '\t' 'NR==1 || $2!="OK"' "$MERGED/merge_report.tsv"
#  n_not_ok=$(awk -F '\t' 'NR>1 && $2!="OK"{c++} END{print c+0}' "$MERGED/merge_report.tsv")
#  echo -e "merge_status\tnon_ok_rows\t$([[ "$n_not_ok" -eq 0 ]] && echo OK || echo WARN)\tcount=${n_not_ok}" >> "$SUMMARY"
#else
#  echo "WARN: merge_report.tsv not found in $MERGED"
#  echo -e "merge_status\tmerge_report.tsv\tWARN\tmissing" >> "$SUMMARY"
#fi

#echo "=== 2) Gzip integrity of merged files ==="
#shopt -s nullglob
#merged_files=("$MERGED"/*.ccs.merged.fastq.gz)
#if [[ ${#merged_files[@]} -eq 0 ]]; then
#  echo "ERROR: no merged fastq files found in $MERGED" >&2
#  echo -e "gzip_test\tmerged_files\tERROR\tnone_found" >> "$SUMMARY"
#  exit 1
#fi

#for f in "${merged_files[@]}"; do
#  if ! gzip -t "$f" 2>/dev/null; then
#    echo "$f" >> "$BROKEN_GZIP"
#  fi
#done

#n_bad_gzip=$(wc -l < "$BROKEN_GZIP")
#echo -e "gzip_test\tbroken_gzip\t$([[ "$n_bad_gzip" -eq 0 ]] && echo OK || echo FAIL)\tcount=${n_bad_gzip}" >> "$SUMMARY"


echo "=== 3) FASTQ 4-line structure check ==="
for f in "${merged_files[@]}"; do
  mod=$(gzip -cd "$f" | awk 'END{print NR%4}')
  if [[ "$mod" -ne 0 ]]; then
    echo -e "$f\tNR%4=${mod}" >> "$BROKEN_FASTQ"
  fi
done

n_bad_fastq=$(wc -l < "$BROKEN_FASTQ")
echo -e "fastq_structure\tbroken_fastq\t$([[ "$n_bad_fastq" -eq 0 ]] && echo OK || echo FAIL)\tcount=${n_bad_fastq}" >> "$SUMMARY"


echo "=== 4) Source vs merged read-count parity (sample-level) ==="
awk -F '\t' 'NF>=2 && $1!~/^#|sampleName/ && $2!="-"{print $1"\t"$2}' "$MANIFEST" | \
while IFS=$'\t' read -r sample client; do
  merged_file="$MERGED/${sample}.ccs.merged.fastq.gz"
  [[ -f "$merged_file" ]] || continue

  archive=''
  for r in $ROOTS; do
    [[ -d "$r" ]] || continue
    hit=$(find "$r" -type f -name "${client}_clean.tar" ! -name '._*' 2>/dev/null | head -n1 || true)
    if [[ -n "$hit" ]]; then
      archive="$hit"
      break
    fi
  done

  if [[ -z "$archive" ]]; then
    echo -e "$sample\t$client" >> "$NOARCHIVE"
    continue
  fi

  src=0
  while IFS= read -r m; do
    [[ -z "$m" ]] && continue
    if [[ "$m" == *.gz ]]; then
      n=$(tar -xOf "$archive" "$m" | gzip -cd | awk 'END{print NR/4}')
    else
      n=$(tar -xOf "$archive" "$m" | awk 'END{print NR/4}')
    fi
    src=$((src+n))
  done < <(tar -tf "$archive" | awk '/\.(fastq|fq)(\.gz)?$/ && $0 !~ /(^|\/)\._/ {print}')

  dst=$(gzip -cd "$merged_file" | awk 'END{print NR/4}')

  if [[ "$src" -ne "$dst" ]]; then
    echo -e "$sample\t$client\t$src\t$dst\t$archive\t$merged_file" >> "$MISMATCH"
  fi
done

n_mismatch=$(wc -l < "$MISMATCH")
n_noarchive=$(wc -l < "$NOARCHIVE")

echo -e "read_parity\tmismatch\t$([[ "$n_mismatch" -eq 0 ]] && echo OK || echo FAIL)\tcount=${n_mismatch}" >> "$SUMMARY"
echo -e "read_parity\tno_archive\t$([[ "$n_noarchive" -eq 0 ]] && echo OK || echo WARN)\tcount=${n_noarchive}" >> "$SUMMARY"


echo
echo "Validation finished"
echo "Summary: $SUMMARY"
echo "Mismatches: $MISMATCH"
echo "No archive: $NOARCHIVE"
echo "Broken gzip: $BROKEN_GZIP"
echo "Broken FASTQ: $BROKEN_FASTQ"
