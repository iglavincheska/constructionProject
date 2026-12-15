#!/bin/bash
#SBATCH --job-name=archive_p958
#SBATCH --output=/cluster/scratch/iglavinchesk/3_PacBio/logs/archive_p958_%j.out
#SBATCH --error=/cluster/scratch/iglavinchesk/3_PacBio/logs/archive_p958_%j.err
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2G

set -euo pipefail

SRC_BASE="/cluster/scratch/iglavinchesk"
WORK_ROOT="/cluster/work/gdc/shared/p958"
DEST_BASE="${WORK_ROOT}/evolution_assemblies_wip"

RUNSTAMP="$(date +%Y%m%d_%H%M%S)"
MANIFEST_DIR="${DEST_BASE}/_manifests"
COPIED_LIST="${MANIFEST_DIR}/copied_${RUNSTAMP}.tsv"
SKIPPED_LIST="${MANIFEST_DIR}/skipped_${RUNSTAMP}.tsv"
ERROR_LIST="${MANIFEST_DIR}/errors_${RUNSTAMP}.tsv"

mkdir -p "${DEST_BASE}" "${MANIFEST_DIR}"

# Archive scope requested by user.
ROOTS=(
  "3_PacBio"
  "2_RNAseq"
)

# Raw-data path detector used for "already present in /cluster/work/gdc/shared/p958" skips.
is_raw_path() {
  local rel="$1"
  [[ "$rel" =~ (^|/)(0_rawdata|0_raw_data|rawdata|raw_data|0_data|merged_fastq)(/|$) ]]
}

# SLURM log/error exclusions requested by user.
is_slurm_log_or_err() {
  local rel="$1"
  local base
  base="$(basename "$rel")"

  [[ "$rel" == */logs/* ]] && return 0
  [[ "$base" == slurm-*.out ]] && return 0
  [[ "$base" == slurm-*.err ]] && return 0
  [[ "$base" == *.out ]] && return 0
  [[ "$base" == *.err ]] && return 0

  return 1
}

echo -e "status\trelpath\treason_or_target" > "$COPIED_LIST"
echo -e "status\trelpath\treason" > "$SKIPPED_LIST"
echo -e "status\trelpath\terror" > "$ERROR_LIST"

total=0
copied=0
skipped=0
errors=0

for root in "${ROOTS[@]}"; do
  src_root="${SRC_BASE}/${root}"
  if [[ ! -d "$src_root" ]]; then
    echo "WARN: missing source root: $src_root"
    continue
  fi

  while IFS= read -r -d '' src_file; do
    total=$((total + 1))

    rel="${src_file#${SRC_BASE}/}"

    if is_slurm_log_or_err "$rel"; then
      echo -e "SKIP\t${rel}\tslurm_log_or_err_excluded" >> "$SKIPPED_LIST"
      skipped=$((skipped + 1))
      continue
    fi

    # Skip raw-data files only when already present in shared work.
    if is_raw_path "$rel"; then
      if [[ -e "${WORK_ROOT}/${rel}" || -e "${WORK_ROOT}/${rel}.gz" ]]; then
        echo -e "SKIP\t${rel}\traw_data_already_present_in_work" >> "$SKIPPED_LIST"
        skipped=$((skipped + 1))
        continue
      fi
    fi

    dest_plain="${DEST_BASE}/${rel}"
    dest_dir="$(dirname "$dest_plain")"
    mkdir -p "$dest_dir"

    # If source is already compressed, copy as-is; otherwise write gzipped copy.
    case "$src_file" in
      *.gz|*.bgz|*.bz2|*.xz|*.zip|*.zst)
        if [[ -e "$dest_plain" ]]; then
          echo -e "SKIP\t${rel}\tdestination_exists" >> "$SKIPPED_LIST"
          skipped=$((skipped + 1))
        else
          if cp -a "$src_file" "$dest_plain"; then
            echo -e "COPY\t${rel}\t${dest_plain}" >> "$COPIED_LIST"
            copied=$((copied + 1))
          else
            echo -e "ERROR\t${rel}\tcp_failed" >> "$ERROR_LIST"
            errors=$((errors + 1))
          fi
        fi
        ;;
      *)
        dest_gz="${dest_plain}.gz"
        if [[ -e "$dest_gz" ]]; then
          echo -e "SKIP\t${rel}\tdestination_gz_exists" >> "$SKIPPED_LIST"
          skipped=$((skipped + 1))
        else
          if gzip -c "$src_file" > "$dest_gz"; then
            echo -e "COPY\t${rel}\t${dest_gz}" >> "$COPIED_LIST"
            copied=$((copied + 1))
          else
            rm -f "$dest_gz"
            echo -e "ERROR\t${rel}\tgzip_failed" >> "$ERROR_LIST"
            errors=$((errors + 1))
          fi
        fi
        ;;
    esac
  done < <(find "$src_root" -type f -print0)
done

SUMMARY="${MANIFEST_DIR}/summary_${RUNSTAMP}.txt"
{
  echo "Run stamp: ${RUNSTAMP}"
  echo "Source base: ${SRC_BASE}"
  echo "Destination base: ${DEST_BASE}"
  echo "Total files scanned: ${total}"
  echo "Copied: ${copied}"
  echo "Skipped: ${skipped}"
  echo "Errors: ${errors}"
  echo "Copied list: ${COPIED_LIST}"
  echo "Skipped list: ${SKIPPED_LIST}"
  echo "Error list: ${ERROR_LIST}"
} > "$SUMMARY"

cat "$SUMMARY"
