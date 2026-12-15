#!/bin/bash
#SBATCH --job-name=untar_merge_fastq
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=00:30:00
#SBATCH --output=untar_merge_fastq.%A_%a.log

set -euo pipefail

# Low-resource defaults; override with --export=ALL,VAR=value when calling sbatch.
MANIFEST="${MANIFEST:-/cluster/scratch/iglavinchesk/3_PacBio/0_data/postevol_Pacbio/samples_B1/BMK_DATA_20251126184553_1/Data/sampleName_clientId.sanitized copy.txt}"
SEARCH_ROOT="${SEARCH_ROOT:-/cluster/scratch/iglavinchesk/3_PacBio/0_data/postevol_Pacbio}"
SEARCH_ROOTS="${SEARCH_ROOTS:-${SEARCH_ROOT} /cluster/scratch/iglavinchesk/3_PacBio/0_data/Data}"
OUTROOT="${OUTROOT:-/cluster/scratch/iglavinchesk/3_PacBio/0_data/postevol_Pacbio/merged_fastq}"
WORKROOT="${WORKROOT:-${SLURM_TMPDIR:-/tmp}/${USER}/untar_merge_fastq_${SLURM_JOB_ID:-manual}}"

mkdir -p "$OUTROOT" "$WORKROOT"
RAW_MAP="$WORKROOT/raw_sample_archives.tsv"
MAP="$WORKROOT/sample_archives.tsv"
SAMPLES="$WORKROOT/samples.list"
REPORT="$OUTROOT/merge_report.tsv"

if [[ ! -s "$MANIFEST" ]]; then
  echo "ERROR: manifest not found or empty: $MANIFEST" >&2
  exit 1
fi

# Build a map: sample -> archive path.
# The table can have variable columns; we read sample (col1), clientId (col2), and
# look for the last field that looks like a path.
> "$RAW_MAP"
while IFS=$'\t' read -r -a cols; do
  [[ ${#cols[@]} -lt 2 ]] && continue

  sample="${cols[0]}"
  client="${cols[1]}"

  [[ -z "$sample" ]] && continue
  [[ "$sample" == "sampleName" || "$sample" =~ ^# ]] && continue

  path_hint=""
  i=$(( ${#cols[@]} - 1 ))
  while (( i >= 2 )); do
    v="${cols[$i]}"
    if [[ "$v" == /* || "$v" == "??/"* ]]; then
      path_hint="$v"
      break
    fi
    ((i--))
  done

  # Normalize malformed path hints.
  if [[ "$path_hint" == "??/"* ]]; then
    path_hint="/${path_hint#??/}"
  fi

  archive=""
  if [[ -n "$path_hint" && -f "$path_hint" ]]; then
    archive="$path_hint"
  fi

  # Fallback search by client id when path is missing/bad/-.
  if [[ -z "$archive" && "$client" != "-" && -n "$client" ]]; then
    for root in $SEARCH_ROOTS; do
      [[ -d "$root" ]] || continue
      archive="$(find "$root" -type f -name "${client}_clean.tar" ! -name "._*" 2>/dev/null | head -n 1 || true)"
      if [[ -z "$archive" ]]; then
        archive="$(find "$root" -type f -name "${client}_clean.tar.gz" ! -name "._*" 2>/dev/null | head -n 1 || true)"
      fi
      [[ -n "$archive" ]] && break
    done
  fi

  if [[ -n "$archive" && -f "$archive" ]]; then
    base="$(basename "$archive")"
    [[ "$base" == ._* ]] && continue
    printf "%s\t%s\n" "$sample" "$archive" >> "$RAW_MAP"
  else
    printf "%s\t%s\tMISSING_ARCHIVE\n" "$sample" "$client" >> "$REPORT.missing"
  fi
done < "$MANIFEST"

if [[ ! -s "$RAW_MAP" ]]; then
  echo "ERROR: no valid archives could be resolved from manifest." >&2
  exit 1
fi

sort -u "$RAW_MAP" > "$MAP"
cut -f1 "$MAP" | sort -u > "$SAMPLES"

nsamples=$(wc -l < "$SAMPLES")
echo "Resolved $nsamples samples with archives."

process_one_sample() {
  local sample="$1"
  local tmp_out="$WORKROOT/${sample}.tmp.fastq.gz"
  local final_out="$OUTROOT/${sample}.ccs.merged.fastq.gz"

  rm -f "$tmp_out"

  local n_arch=0
  local n_fastq=0

  while IFS=$'\t' read -r s archive; do
    [[ "$s" != "$sample" ]] && continue
    ((n_arch+=1))

    while IFS= read -r member; do
      [[ -z "$member" ]] && continue
      ((n_fastq+=1))

      # Stream from tar without full extraction.
      if [[ "$member" == *.gz ]]; then
        tar -xOf "$archive" "$member" >> "$tmp_out"
      else
        tar -xOf "$archive" "$member" | gzip -c >> "$tmp_out"
      fi
    done < <(tar -tf "$archive" | awk '/\.(fastq|fq)(\.gz)?$/ && $0 !~ /(^|\/)\._/ {print}')

  done < "$MAP"

  if [[ -s "$tmp_out" ]]; then
    mv "$tmp_out" "$final_out"
    printf "%s\tOK\t%d\t%d\t%s\n" "$sample" "$n_arch" "$n_fastq" "$final_out" >> "$REPORT"
  else
    rm -f "$tmp_out"
    printf "%s\tNO_FASTQ_IN_ARCHIVES\t%d\t0\t-\n" "$sample" "$n_arch" >> "$REPORT"
  fi
}

if [[ ! -s "$REPORT" ]]; then
  echo -e "sample\tstatus\tn_archives\tn_fastq_entries\toutput" > "$REPORT"
fi

if [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
  sample="$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SAMPLES")"
  if [[ -z "$sample" ]]; then
    echo "Task ${SLURM_ARRAY_TASK_ID}: no sample at this index (n=$nsamples)."
    exit 0
  fi
  echo "Task ${SLURM_ARRAY_TASK_ID}/${nsamples}: processing $sample"
  process_one_sample "$sample"
else
  echo "No array index set; processing all samples sequentially."
  while IFS= read -r sample; do
    [[ -z "$sample" ]] && continue
    echo "Processing $sample"
    process_one_sample "$sample"
  done < "$SAMPLES"
fi

if [[ -s "$REPORT.missing" ]]; then
  echo "Some samples had missing archives: $REPORT.missing"
fi

echo "Done. Report: $REPORT"
