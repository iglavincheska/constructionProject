#!/usr/bin/env bash
#SBATCH --job-name=hic_plot
#SBATCH --time=00:10:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
# Array: one task per sample x resolution (tasks/plot.tsv).
# hicPlotMatrix on the summed sample matrix:
#   - whole genome, if resolution >= PLOT_GENOME_MIN_RES
#   - one figure with a panel per chromosome/scaffold >= PLOT_MIN_CHROM_LEN,
#     if resolution <= PLOT_CHROM_MAX_RES
#   - for each PLOT_PAIRS entry A,B: A+B together (2x2 incl. intra) and A x B only
# Raw (uncorrected) counts, log1p scale.
# Output: 4_plots/<sample>/bin<res>/<sample>_bin<res>_{genome,perChromosome}.png
#         4_plots/<sample>/bin<res>/pairs/<sample>_bin<res>_{A_B,A_x_B}.png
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
    hicPlotMatrix --matrix "$H5" --outFileName "${out%.png}.tmp.png" --log1p \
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

# chromosomes/scaffolds >= PLOT_MIN_CHROM_LEN, in assembly order
if (( RES <= PLOT_CHROM_MAX_RES )); then
    mapfile -t CHROMS < <(awk -F'\t' -v m="$PLOT_MIN_CHROM_LEN" '$2 >= m {print $1}' "$FAI")
    (( ${#CHROMS[@]} > 0 )) || die "no sequences >= ${PLOT_MIN_CHROM_LEN} bp in $FAI"
    echo "  per-chromosome panel: ${#CHROMS[@]} sequences >= ${PLOT_MIN_CHROM_LEN} bp"
    plot "${P}_perChromosome.png" "${SAMPLE} ${LABEL} per chromosome" \
        --perChromosome --chromosomeOrder "${CHROMS[@]}"
else
    echo "  per-chromosome panel skipped (${LABEL} > $(bin_label "$PLOT_CHROM_MAX_RES"); set PLOT_CHROM_MAX_RES to change)"
fi
# ---- chromosome pairs ---------------------------------------------------------
in_fai() { awk -F'\t' -v c="$1" '$1 == c {f=1} END {exit !f}' "$FAI"; }
safe()   { echo "$1" | tr ':' '_' ; }

for pair in $PLOT_PAIRS; do
    [[ "$pair" == *,* ]] || die "PLOT_PAIRS entry '$pair' must be A,B"
    A="${pair%%,*}"; B="${pair#*,}"
    cA="${A%%:*}"; cB="${B%%:*}"
    if ! in_fai "$cA" || ! in_fai "$cB"; then
        echo "  WARNING: skipping pair $pair (not in $(basename "$FAI"))"; continue
    fi
    mkdir -p "$D/pairs"
    PP="$D/pairs/${SAMPLE}_bin${LABEL}"
    if [[ "$A" == *:* || "$B" == *:* ]]; then
        # sub-regions: only the A x B block can be drawn
        plot "${PP}_$(safe "$A")_x_$(safe "$B").png" "${SAMPLE} ${LABEL} ${A} x ${B}" \
            --region "$A" --region2 "$B"
    else
        plot "${PP}_${A}_${B}.png" "${SAMPLE} ${LABEL} ${A} + ${B}" --chromosomeOrder "$A" "$B"
        plot "${PP}_${A}_x_${B}.png" "${SAMPLE} ${LABEL} ${A} x ${B}" --region "$A" --region2 "$B"
    fi
done

echo "[$(date)] done: $D"