#!/bin/bash
# =============================================================================
# SLURM array job: per-contig strain origin classification
# For each sample, maps all unplaced contigs AND scaffolds against all strain
# references to determine which strain each sequence most likely originates from
#
# Uses read coverage from HiFi reads as a secondary line of evidence:
#   - Map HiFi reads to the final assembly
#   - Compare per-contig coverage to genome-wide mean
#   - Contigs with coverage << mean may originate from a minority contaminant
#
# Outputs per sample (in 7_strain_origin/):
#   contig_strain_origin.tsv  — per-contig: best_ref, identity, coverage, read_depth, call
#   strain_origin_summary.txt — human-readable summary
#
# Run AFTER run_cleanup_scaffold_array.sh has completed for all samples
# Submit with: sbatch run_contig_strain_origin.sh
# =============================================================================

#SBATCH --job-name=strain_origin
#SBATCH --array=0-1%10
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:30:00
#SBATCH --output=/cluster/scratch/iglavinchesk/3_PacBio/logs/strain_origin_%A_%a.out
#SBATCH --error=/cluster/scratch/iglavinchesk/3_PacBio/logs/strain_origin_%A_%a.err

set -eo pipefail

# =============================================================================
# PATHS
# =============================================================================
READS_DIR="/cluster/scratch/iglavinchesk/3_PacBio/0_data/postevol_Pacbio/merged_fastq"
REF_DIR="/cluster/scratch/iglavinchesk/2_RNAseq/2_reference_genomes/assemblies"
ASM_BASE="/cluster/scratch/iglavinchesk/3_PacBio/2_scaffolded"
LOG_DIR="/cluster/scratch/iglavinchesk/3_PacBio/logs"

# Identity threshold for a hit to be considered meaningful
IDENTITY_THRESHOLD=70.0
# Coverage ratio threshold: if read depth < DEPTH_RATIO_THRESH * mean_depth
# flag as potential minority strain
DEPTH_RATIO_THRESH=0.4

mkdir -p "$LOG_DIR"

# =============================================================================
# LOAD MODULES
# =============================================================================
source /cluster/project/gdc/shared/stack/GDCstack.sh
module load ragtag/2.1.0   # loads minimap2/2.28
module load samtools
module load seqkit

# =============================================================================
# SAMPLE LIST
# =============================================================================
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
    "ISY92_+dim2_18C_R1_p"
    "ISY92_+dim2_18C_R2_p"
    "ISY92_-dim2_18C_R1_p"
    "ISY92_-dim2_18C_R3_p"
    "ISY92_+dim2_parent"
    "ISY92_-dim2_parent"
    "ISY92_WT_18C_R1_p"
    "ISY92_WT_18C_R2_p"
    "ISY92_WT_18C_R3_p"
    "ISY92_WT_parent"
)

# =============================================================================
# REFERENCE FUNCTIONS
# =============================================================================
get_expected_ref() {
    local sample="$1"
    if [[ "$sample" == 3D7* ]];      then echo "ST99CH_3D7.fa"
    elif [[ "$sample" == IPO323* ]];  then echo "Zymoseptoria_tritici.MG2.dna.toplevel.mt+.fa"
    elif [[ "$sample" == IR0126B* ]]; then echo "IR01_26b.fa"
    elif [[ "$sample" == IR0148B* ]]; then echo "IR01_48b.fa"
    elif [[ "$sample" == ISY92* ]];   then echo "ISY92.fa"
    else echo "UNKNOWN"
    fi
}

# =============================================================================
# GET THIS JOB'S SAMPLE
# =============================================================================
SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"
READS="${READS_DIR}/${SAMPLE}.ccs.merged.fastq.gz"
EXPECTED_REF=$(get_expected_ref "$SAMPLE")
FINAL_FA="${ASM_BASE}/${SAMPLE}/4_gapfilled/${SAMPLE}.final.fa"
REF_CHROM_LIST="${ASM_BASE}/${SAMPLE}/2_ragtag/ref_chrom_ragtag_names.txt"
SAMPLEDIR="${ASM_BASE}/${SAMPLE}"
OUTDIR="${SAMPLEDIR}/7_strain_origin"
mkdir -p "$OUTDIR"

echo "======================================================"
echo "SLURM array task ID : $SLURM_ARRAY_TASK_ID"
echo "Sample              : $SAMPLE"
echo "Expected reference  : $EXPECTED_REF"
echo "Final assembly      : $FINAL_FA"
echo "Start time          : $(date)"
echo "======================================================"

# Sanity checks
if [[ ! -f "$FINAL_FA" || ! -s "$FINAL_FA" ]]; then
    echo "ERROR: Final assembly not found: $FINAL_FA"
    echo "Has run_cleanup_scaffold_array.sh completed for this sample?"
    exit 1
fi
if [[ ! -f "$REF_CHROM_LIST" ]]; then
    echo "ERROR: ref_chrom_ragtag_names.txt not found — run main pipeline first"
    exit 1
fi
if [[ ! -f "$READS" ]]; then
    echo "ERROR: Reads not found: $READS"; exit 1
fi

# Collect all strain references
mapfile -t ALL_REFS < <(find "$REF_DIR" -maxdepth 1 -name "*.fa" \
    ! -name "Zymoseptoria_tritici.MG2*" \
    | sort)

echo "References: ${#ALL_REFS[@]}"
for r in "${ALL_REFS[@]}"; do echo "  $(basename $r)"; done

# =============================================================================
# STEP 1: MAP ALL SEQUENCES AGAINST ALL STRAIN REFERENCES
# --secondary=no: single best hit per sequence per reference
# Rank by identity * coverage to avoid spurious short perfect matches
# =============================================================================
HITS_DIR="${OUTDIR}/ref_hits"
mkdir -p "$HITS_DIR"

echo ""
echo "--- Step 1: Mapping assembly sequences against all references ---"

for REF_FA in "${ALL_REFS[@]}"; do
    REF_NAME=$(basename "$REF_FA")
    PAF_OUT="${HITS_DIR}/${REF_NAME%.fa}.paf"

    if [[ -f "$PAF_OUT" ]]; then
        echo "  Already mapped vs $REF_NAME, skipping."
        continue
    fi

    echo "  Mapping vs $REF_NAME ..."
    minimap2 \
        -x asm5 \
        -t "$SLURM_CPUS_PER_TASK" \
        --secondary=no \
        "$REF_FA" \
        "$FINAL_FA" \
        > "$PAF_OUT" \
        2>/dev/null
done

# =============================================================================
# STEP 2: PARSE ALL PAFs — find best reference per sequence
# Best hit = highest identity * coverage product (avoids short perfect matches
# beating full-length alignments at slightly lower identity)
# =============================================================================
echo ""
echo "--- Step 2: Finding best reference per sequence ---"

BEST_HIT_TSV="${OUTDIR}/best_ref_per_seq.tsv"

# Collect sequence lengths from final assembly
seqkit fx2tab -l -n "$FINAL_FA" \
    | awk '{print $1"\t"$2}' \
    > "${OUTDIR}/seq_lengths.txt"

# Parse all PAFs into best-hit table
echo -e "sequence\tseq_len\tlongest_aln_bp\tbest_ref\tidentity_pct\tcov_pct\tscore\trunner_up_ref\trunner_up_score" \
    > "$BEST_HIT_TSV"

# Use awk to process all PAFs and find best hit per sequence
# Score = identity * coverage (both as fractions 0-1)
# Also track runner-up to measure how clear the best hit is
awk -v id_thresh="$IDENTITY_THRESHOLD" \
    -v len_file="${OUTDIR}/seq_lengths.txt" '
BEGIN {
    while ((getline line < len_file) > 0) {
        split(line, a, "\t")
        seq_len[a[1]] = a[2]
    }
    close(len_file)
}
{
    ref_name = FILENAME
    sub(/.*\//, "", ref_name)
    sub(/\.paf$/, "", ref_name)
    ref_name = ref_name ".fa"

    qname=$1; qlen=$2
    matches=$10; alnlen=$11

    identity = (alnlen > 0) ? (matches / alnlen) * 100 : 0
    if (identity < id_thresh) next

    key = qname SUBSEP ref_name
    query_len[qname] = qlen
    seen_refs[qname][ref_name] = 1

    # Determine sequence type from name
    if (qname ~ /^tel_unplaced/ || qname ~ /^rep_unplaced/ || qname ~ /^unplaced_/) {
        # Unplaced contigs: keep longest single block
        if (!(key in best_aln) || alnlen > best_aln[key]) {
            best_aln[key]      = alnlen
            best_matches[key]  = matches
        }
    } else if (qname ~ /^mt[0-9]*_RagTag/) {
        # Mito: skip
        delete seen_refs[qname][ref_name]
    } else {
        # Scaffolds: sum all alignment blocks
        best_aln[key]     += alnlen
        best_matches[key] += matches
    }
}
END {
    for (qname in query_len) {
        qlen      = query_len[qname]
        top_score = -1
        top_ref   = "."
        top_id    = 0
        top_cov   = 0
        top_aln   = 0
        ru_ref    = "."
        ru_score  = 0

        for (ref_name in seen_refs[qname]) {
            key     = qname SUBSEP ref_name
            tot_aln = best_aln[key]
            tot_mat = best_matches[key]

            identity = (tot_aln > 0) ? (tot_mat / tot_aln) * 100 : 0
            cov      = (qlen   > 0) ? (tot_aln / qlen)   * 100 : 0
            if (cov > 100) cov = 100
            score    = (identity / 100) * (cov / 100)

            if (score > top_score) {
                ru_ref   = top_ref
                ru_score = top_score
                top_score = score
                top_ref   = ref_name
                top_id    = identity
                top_cov   = cov
                top_aln   = tot_aln
            } else if (score > ru_score && ref_name != top_ref) {
                ru_ref   = ref_name
                ru_score = score
            }
        }

        printf "%s\t%d\t%d\t%s\t%.2f\t%.2f\t%.4f\t%s\t%.4f\n",
            qname, qlen, top_aln,
            top_ref, top_id, top_cov, top_score,
            ru_ref, ru_score
    }

    # Sequences with no hit above threshold
    for (q in seq_len) {
        if (!(q in query_len))
            printf "%s\t%d\t0\t.\t0\t0\t0\t.\t0\n", q, seq_len[q]
    }
}' "${HITS_DIR}"/*.paf >> "$BEST_HIT_TSV"

# =============================================================================
# STEP 3: MAP HiFi READS BACK TO FINAL ASSEMBLY
# Get per-sequence read depth to use as secondary evidence
# Minority strain contigs should show lower coverage than the majority
# =============================================================================
echo ""
echo "--- Step 3: Mapping HiFi reads to final assembly for coverage ---"

READ_BAM="${OUTDIR}/reads_vs_assembly.bam"
COVERAGE_TSV="${OUTDIR}/per_seq_coverage.tsv"

if [[ -f "$COVERAGE_TSV" ]]; then
    echo "  Coverage already computed, skipping."
else
    echo "  Aligning reads..."
    minimap2 \
        -ax map-hifi \
        -t "$SLURM_CPUS_PER_TASK" \
        "$FINAL_FA" \
        "$READS" \
        2>/dev/null \
        | samtools sort -@ "$SLURM_CPUS_PER_TASK" \
        -o "$READ_BAM"

    samtools index "$READ_BAM"

    echo "  Computing per-sequence coverage..."
    samtools coverage "$READ_BAM" \
        | awk 'BEGIN{OFS="\t"} NR==1{print; next} {print}' \
        > "$COVERAGE_TSV"

    # Clean up BAM to save space
    rm -f "$READ_BAM" "${READ_BAM}.bai"
fi

# Compute genome-wide mean depth from coverage file
MEAN_DEPTH=$(awk -F'\t' '
    NR==1{next}
    {
        bases += ($3 - $2 + 1) * $7
        total += ($3 - $2 + 1)
    }
    END{print (total > 0) ? bases/total : 0}
' "$COVERAGE_TSV")

echo "  Genome-wide mean read depth: $MEAN_DEPTH"

# =============================================================================
# STEP 4: COMBINE REFERENCE HITS + READ DEPTH → STRAIN ORIGIN CALL
# Logic:
#   NO_HIT            → no reference hit above threshold — novel or contaminant
#   EXPECTED          → best ref matches expected strain, score clearly best
#   EXPECTED_WEAK     → best ref matches expected but runner-up is close
#                       (score difference < 0.05) — ambiguous region
#   UNEXPECTED        → best ref is a different strain than expected
#                       AND score clearly better than expected ref
#   UNEXPECTED_WEAK   → best ref is different strain but margin is small
#   AMBIGUOUS         → scores too similar to call confidently
# =============================================================================
echo ""
echo "--- Step 4: Strain origin classification ---"

ORIGIN_TSV="${OUTDIR}/contig_strain_origin.tsv"

echo -e "sequence\tseq_len\tlongest_aln_bp\tseq_type\tbest_ref\tidentity_pct\tcov_pct\tref_score\trunner_up_ref\trunner_up_score\tscore_margin\tmean_depth\tseq_depth\tdepth_ratio\tstrain_origin_call" \
    > "$ORIGIN_TSV"

# Join best_hit_tsv with coverage tsv and classify
awk -F'\t' \
    -v expected="$EXPECTED_REF" \
    -v mean_depth="$MEAN_DEPTH" \
    -v depth_ratio_thresh="$DEPTH_RATIO_THRESH" \
    -v cov_file="$COVERAGE_TSV" '
BEGIN {
    while ((getline line < cov_file) > 0) {
        split(line, a, "\t")
        if (a[1] == "#rname") continue
        seq_depth[a[1]] = a[7]
    }
    close(cov_file)
}
NR==1 { next }
{
    seq         = $1
    seq_len     = $2
    longest_aln = $3
    best_ref    = $4
    identity    = $5
    cov_pct     = $6
    score       = $7
    ru_ref      = $8
    ru_score    = $9

    depth       = (seq in seq_depth) ? seq_depth[seq] : 0
    depth_ratio = (mean_depth > 0)   ? depth / mean_depth : 0

    if      (seq ~ /^tel_unplaced/)    seq_type = "telomeric"
    else if (seq ~ /^rep_unplaced/)    seq_type = "repetitive_unplaced"
    else if (seq ~ /^unplaced_/)       seq_type = "unique_unplaced"
    else if (seq ~ /^mt[0-9]*_RagTag/) seq_type = "mito"
    else if (seq ~ /_RagTag$/)         seq_type = "scaffold"
    else                               seq_type = "other"

    margin = score - ru_score

    if (best_ref == ".") {
        call = "NO_HIT"
    } else if (best_ref == expected) {
        if (margin >= 0.05)
            call = "EXPECTED"
        else
            call = "EXPECTED_WEAK — runner_up=" ru_ref " margin=" sprintf("%.3f", margin)
    } else {
        if (margin >= 0.05)
            call = "UNEXPECTED — best=" best_ref " expected=" expected
        else if (margin >= 0.01)
            call = "UNEXPECTED_WEAK — best=" best_ref " margin=" sprintf("%.3f", margin)
        else
            call = "AMBIGUOUS — best=" best_ref " vs " expected " margin=" sprintf("%.4f", margin)
    }

    if (depth_ratio < depth_ratio_thresh && depth > 0 && seq_type != "mito")
        call = call " [LOW_DEPTH=" sprintf("%.1f", depth_ratio) "x_mean]"

    printf "%s\t%d\t%d\t%s\t%s\t%.2f\t%.2f\t%.4f\t%s\t%.4f\t%.4f\t%.2f\t%.2f\t%.3f\t%s\n",
        seq, seq_len, longest_aln, seq_type,
        best_ref, identity, cov_pct, score,
        ru_ref, ru_score, margin,
        mean_depth, depth, depth_ratio,
        call
}' "$BEST_HIT_TSV" >> "$ORIGIN_TSV"

# =============================================================================
# STEP 5: SUMMARY REPORT
# =============================================================================
echo ""
echo "--- Step 5: Summary report ---"

SUMMARY="${OUTDIR}/strain_origin_summary.txt"

{
echo "======================================================"
echo "STRAIN ORIGIN REPORT: $SAMPLE"
echo "Expected reference  : $EXPECTED_REF"
echo "Generated           : $(date)"
echo "======================================================"
echo ""

echo "=== CALL SUMMARY ==="
awk -F'\t' 'NR>1 {
    split($14, parts, " ")
    counts[parts[1]]++
    type_counts[$3][parts[1]]++
}
END {
    printf "  %-25s %s\n", "Call", "Count"
    printf "  %-25s %s\n", "----", "-----"
    for (c in counts) printf "  %-25s %d\n", c, counts[c]
}' "$ORIGIN_TSV"

echo ""
echo "=== UNEXPECTED / AMBIGUOUS SEQUENCES ==="
NUNEXPECTED=$(awk -F'\t' 'NR>1 && $14~/UNEXPECTED|AMBIGUOUS|NO_HIT/' \
    "$ORIGIN_TSV" | wc -l)

if [[ "$NUNEXPECTED" -eq 0 ]]; then
    echo "  None — all sequences consistent with expected reference ($EXPECTED_REF)"
else
    printf "  %-35s %-15s %-8s %-8s %-8s %-8s %-10s %s\n" \
        "sequence" "seq_type" "length" "identity" "cov%" "depth_r" "score" "call"
    awk -F'\t' 'NR>1 && $14~/UNEXPECTED|AMBIGUOUS|NO_HIT/ {
        printf "  %-35s %-15s %-8d %-8.1f %-8.1f %-8.3f %-10.4f %s\n",
            $1, $3, $2, $5, $6, $13, $7, $14
    }' "$ORIGIN_TSV" | sort -k4,4
fi

echo ""
echo "=== LOW DEPTH SEQUENCES ==="
NLOWDEPTH=$(awk -F'\t' 'NR>1 && $14~/LOW_DEPTH/' "$ORIGIN_TSV" | wc -l)
if [[ "$NLOWDEPTH" -eq 0 ]]; then
    echo "  None"
else
    printf "  %-35s %-15s %-10s %-10s %-8s %s\n" \
        "sequence" "seq_type" "depth" "mean_depth" "ratio" "call"
    awk -F'\t' 'NR>1 && $14~/LOW_DEPTH/ {
        printf "  %-35s %-15s %-10.2f %-10.2f %-8.3f %s\n",
            $1, $3, $12, $11, $13, $14
    }' "$ORIGIN_TSV"
fi

echo ""
echo "=== PER-SEQUENCE-TYPE BREAKDOWN ==="
awk -F'\t' 'NR>1 {
    seq_type = $3
    split($14, parts, " ")
    call = parts[1]
    type_call[seq_type][call]++
    type_total[seq_type]++
}
END {
    for (t in type_total) {
        printf "\n  %s (n=%d):\n", t, type_total[t]
        for (c in type_call[t]) {
            printf "    %-25s %d\n", c, type_call[t][c]
        }
    }
}' "$ORIGIN_TSV"

echo ""
echo "Full results: $ORIGIN_TSV"
echo "======================================================"
} | tee "$SUMMARY"

echo ""
echo "======================================================"
echo "Finished: $SAMPLE"
echo "Origin TSV : $ORIGIN_TSV"
echo "Summary    : $SUMMARY"
echo "End time   : $(date)"
echo "======================================================"