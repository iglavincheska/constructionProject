#!/usr/bin/env bash
#SBATCH --job-name=hic_plot
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=32G
# Array: one task per sample x resolution (tasks/plot.tsv).
# hicPlotMatrix on the summed sample matrix:
#   - whole genome, if resolution >= PLOT_GENOME_MIN_RES
#   - each chromosome/scaffold >= PLOT_MIN_CHROM_LEN
# Raw (uncorrected) counts, log1p scale.
# Output: 4_plots/<sample>/bin<res>/<sample>_bin<res>_{genome,<chrom>}.png
set -euo pipefail
HIC_SCRIPTS="${HIC_SCRIPTS:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis/1_hic/1_scripts}"
source "${HIC_SCRIPTS}/00_config.sh"
load_env

IFS=$'\t' read -r SAMPLE RES <<< "$(pick_task plot "${SLURM_ARRAY_TASK_ID:?}")"
LABEL=$(bin_label "$RES")
H5=$(sample_h5 "$SAMPLE" "$RES")
FAI="$(ref_of "$SAMPLE").fai"
need "$H5" "$FAI"
D="${PLOT_DIR}/${SAMPLE}/bin${LABEL}"; mkdir -p "$D"
P="$D/${SAMPLE}_bin${LABEL}"

plot() {  # plot <out.png> <title> [extra hicPlotMatrix args...]
    local out="$1" title="$2"; shift 2
    if [[ -s "$out" ]]; then echo "  exists: $(basename "$out")"; return 0; fi
    echo "  $(basename "$out")"
    hicPlotMatrix -m "$H5" -o "${out%.png}.tmp.png" --log1p \
        --colorMap "$PLOT_CMAP" --dpi "$PLOT_DPI" --title "$title" "$@" \
        >> "$D/hicPlotMatrix.log" 2>&1 \
        || die "hicPlotMatrix failed for $(basename "$out"), see $D/hicPlotMatrix.log"
    mv "${out%.png}.tmp.png" "$out"
}

echo "[$(date)] $SAMPLE at $LABEL"

if (( RES >= PLOT_GENOME_MIN_RES )); then
    plot "${P}_genome.png" "${SAMPLE} ${LABEL} genome"
else
    echo "  genome map skipped (${LABEL} < $(bin_label "$PLOT_GENOME_MIN_RES"); set PLOT_GENOME_MIN_RES to change)"
fi

n=0
while IFS=$'\t' read -r chrom len _; do
    (( len >= PLOT_MIN_CHROM_LEN )) || continue
    plot "${P}_${chrom}.png" "${SAMPLE} ${LABEL} ${chrom}" --region "$chrom"
    n=$((n + 1))
done < "$FAI"
echo "  ${n} chromosome maps (sequences >= ${PLOT_MIN_CHROM_LEN} bp)"
echo "[$(date)] done: $D"