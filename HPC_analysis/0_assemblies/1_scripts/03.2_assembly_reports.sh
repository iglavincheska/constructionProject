#!/bin/bash
# =============================================================================
# Aggregate per-sample assembly TSV reports into one cross-sample summary
# Run after all array jobs complete
#
# Usage: bash aggregate_assembly_reports.sh
#
# Output: /cluster/scratch/iglavinchesk/3_PacBio/2_scaffolded/assembly_summary_all.tsv
#         /cluster/scratch/iglavinchesk/3_PacBio/2_scaffolded/assembly_summary_all.txt
# =============================================================================

OUT_DIR="/cluster/scratch/iglavinchesk/3_PacBio/2_scaffolded"
SUMMARY_TSV="${OUT_DIR}/assembly_summary_all.tsv"
SUMMARY_TXT="${OUT_DIR}/assembly_summary_all.txt"

SAMPLES=(
    "3D7_dim2_18C_R1_p"
    "3D7_dim2_parent"
    "3D7_WT_18C_R1_p"
    "3D7_WT_18C_R2_p"
    "3D7_WT_18C_R3_p"
    "3D7_WT_parent"
    "IPO323_dim2_18C_R3_sc"
    "IPO323_dim2_28C_R2_p"
    "IPO323_WT_18C_R1_p"
    "IPO323_WT_18C_R2_sc"
    "IPO323_WT_18C_R3_p"
    "IPO323_WT_18C_R3_sc"
    "IPO323_WT_28C_R3_p"
    "IPO323_WT_28C_R3_sc"
    "IPO323_WT_parent"
    "IR0126B_dim2_18C_R1_p"
    "IR0126B_dim2_18C_R1_sc"
    "IR0126B_dim2_18C_R2_p"
    "IR0126B_dim2_18C_R2_sc"
    "IR0126B_dim2_18C_R3_sc"
    "IR0126B_dim2_28C_R1_sc"
    "IR0126B_dim2_28C_R2_sc"
    "IR0126B_dim2_parent"
    "IR0126B_WT_18C_R1_p"
    "IR0126B_WT_18C_R1_sc"
    "IR0126B_WT_18C_R2_p"
    "IR0126B_WT_18C_R2_sc"
    "IR0126B_WT_18C_R3_p"
    "IR0126B_WT_parent"
    "IR0148B_dim2_18C_R1_p"
    "IR0148B_dim2_18C_R2_p"
    "IR0148B_dim2_parent"
    "IR0148B_WT_18C_R1_p"
    "IR0148B_WT_18C_R3_p"
    "IR0148B_WT_parent"
)

echo "Aggregating assembly reports..."

# Write header
head -1 "${OUT_DIR}/${SAMPLES[0]}/6_report/${SAMPLES[0]}_assembly_summary.tsv" \
    > "$SUMMARY_TSV" 2>/dev/null || \
    echo -e "sample\tn_hifiasm\tbp_hifiasm\tn_nuclear\tbp_nuclear\tn_mito\tbp_mito\tn_placed\tbp_scaffolds\tn_unplaced\tn_tel_unplaced\tn_rep_unplaced\tn_unique_unplaced\tbp_unplaced\tngaps_before\tngaps_after\tn_missing_chroms\tn_contamination_flags" \
    > "$SUMMARY_TSV"

MISSING_SAMPLES=()
for SAMPLE in "${SAMPLES[@]}"; do
    TSV="${OUT_DIR}/${SAMPLE}/6_report/${SAMPLE}_assembly_summary.tsv"
    if [[ -f "$TSV" ]]; then
        tail -n +2 "$TSV" >> "$SUMMARY_TSV"
    else
        MISSING_SAMPLES+=("$SAMPLE")
    fi
done

echo "Aggregated $(( ${#SAMPLES[@]} - ${#MISSING_SAMPLES[@]} )) / ${#SAMPLES[@]} samples"

if [[ ${#MISSING_SAMPLES[@]} -gt 0 ]]; then
    echo "Missing reports for:"
    for s in "${MISSING_SAMPLES[@]}"; do echo "  $s"; done
fi

# Write human-readable summary
{
echo "======================================================"
echo "CROSS-SAMPLE ASSEMBLY SUMMARY"
echo "Generated: $(date)"
echo "======================================================"
echo ""

# Header
printf "%-35s %8s %8s %8s %8s %8s %8s %8s %8s %8s %8s\n" \
    "sample" \
    "n_ctg" "mb_nuc" \
    "n_mt" \
    "placed" "unplaced" \
    "tel" "rep" "uniq" \
    "gaps_b" "gaps_a"

echo "$(printf '%.0s-' {1..120})"

awk -F'\t' 'NR>1 {
    printf "%-35s %8s %8.1f %8s %8s %8s %8s %8s %8s %8s %8s\n",
        $1,
        $2,
        $3/1000000,
        $6,
        $8, $10,
        $11, $12, $13,
        $15, $16
}' "$SUMMARY_TSV"

echo ""
echo "Columns: sample | n_hifiasm_contigs | nuclear_Mb | n_mito |"
echo "         n_placed_chroms | n_unplaced | n_tel | n_rep | n_unique |"
echo "         n_gap_seqs_before | n_gap_seqs_after"
echo ""

# Flag any samples with contamination
echo "=== CONTAMINATION FLAGS ==="
NCONTAM=$(awk -F'\t' 'NR>1 && $18>0' "$SUMMARY_TSV" | wc -l)
if [[ "$NCONTAM" -eq 0 ]]; then
    echo "  No contamination flags across all samples."
else
    echo "  Samples with contamination flags:"
    awk -F'\t' 'NR>1 && $18>0 {
        printf "  %-35s %d flag(s)\n", $1, $18
    }' "$SUMMARY_TSV"
fi

echo ""
echo "=== MISSING CHROMOSOMES ==="
NMISSING=$(awk -F'\t' 'NR>1 && $17>0' "$SUMMARY_TSV" | wc -l)
if [[ "$NMISSING" -eq 0 ]]; then
    echo "  No missing chromosomes across all samples."
else
    echo "  Samples with missing chromosomes:"
    awk -F'\t' 'NR>1 && $17>0 {
        printf "  %-35s %d missing\n", $1, $17
    }' "$SUMMARY_TSV"
fi

echo ""
echo "=== GAP FILLING EFFECT ==="
awk -F'\t' 'NR>1 {
    before += $15; after += $16
    if ($16 < $15) improved++
    total++
}
END {
    printf "  Total gap-containing seqs before: %d\n", before
    printf "  Total gap-containing seqs after : %d\n", after
    printf "  Samples where gaps reduced       : %d / %d\n", improved, total
}' "$SUMMARY_TSV"

echo ""
echo "Full TSV: $SUMMARY_TSV"
echo "======================================================"
} | tee "$SUMMARY_TXT"

echo ""
echo "Done. Reports written to:"
echo "  $SUMMARY_TSV"
echo "  $SUMMARY_TXT"