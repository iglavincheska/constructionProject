#!/usr/bin/env bash
#SBATCH --job-name=hic_sum
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=16G
# Array: one task per sample (tasks/sum.tsv).
# 1. per library: hicMergeMatrixBins BIN_SIZE -> RESOLUTIONS (lib*/ folders)
# 2. hicSumMatrices of the libraries at BIN_SIZE -> sample matrix
# 3. sample matrix: hicMergeMatrixBins -> RESOLUTIONS
# Check library concordance (e.g. hicrep SCC on the lib*/ matrices) before
# trusting the summed matrix.
set -euo pipefail
HIC_SCRIPTS="${HIC_SCRIPTS:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis/1_hic/1_scripts}"
source "${HIC_SCRIPTS}/00_config.sh"
load_env

SAMPLE="$(pick_task sum "${SLURM_ARRAY_TASK_ID:?}")"
OUT_H5=$(sample_h5 "$SAMPLE" "$BIN_SIZE")
mkdir -p "$(dirname "$OUT_H5")"

libs=()
for (( k=0; k<$(n_libs "$SAMPLE"); k++ )); do libs+=("$(lib_h5 "$SAMPLE" "$k" "$BIN_SIZE")"); done
need "${libs[@]}"

for (( k=0; k<${#libs[@]}; k++ )); do
    echo "[$(date)] $SAMPLE lib$k: coarser resolutions"
    merge_resolutions "${libs[$k]}" lib_h5 "$SAMPLE" "$k"
done

if [[ ! -s "$OUT_H5" ]]; then
    if (( ${#libs[@]} == 1 )); then
        echo "[$(date)] $SAMPLE: one library, copying"
        cp "${libs[0]}" "$OUT_H5.tmp.h5"
    else
        echo "[$(date)] $SAMPLE: summing ${#libs[@]} libraries"
        printf '  %s\n' "${libs[@]}"
        hicSumMatrices --matrices "${libs[@]}" --outFileName "$OUT_H5.tmp.h5"
    fi
    mv "$OUT_H5.tmp.h5" "$OUT_H5"
fi

echo "[$(date)] $SAMPLE summed: coarser resolutions"
merge_resolutions "$OUT_H5" sample_h5 "$SAMPLE"

ls -lh "$(dirname "$OUT_H5")"/*.h5
echo "[$(date)] done"