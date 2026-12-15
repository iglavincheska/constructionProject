#!/bin/bash
# =============================================================================
# SLURM array job: diagnose unplaced RagTag contigs
# Runs on all samples to characterise unplaced sequence before deciding
# on patch vs relaxed scaffold parameters
#
# Submit with: sbatch diagnose_unplaced_array.sh
# =============================================================================

#SBATCH --job-name=diag_unplaced
#SBATCH --array=0-52%10
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=8G
#SBATCH --time=00:10:00
#SBATCH --output=/cluster/scratch/iglavinchesk/3_PacBio/logs/diag_%A_%a.out
#SBATCH --error=/cluster/scratch/iglavinchesk/3_PacBio/logs/diag_%A_%a.err

# =============================================================================
# PATHS
# =============================================================================
REF_DIR="/cluster/work/gdc/shared/p958/0_raw_data/2_RNAseq/2_reference_genomes/assemblies"
MITO_DIR="/cluster/scratch/iglavinchesk/2_RNAseq/2_reference_genomes/mito/"
SCAFF_BASE="/cluster/scratch/iglavinchesk/3_PacBio/2_scaffolded"
LOG_DIR="/cluster/scratch/iglavinchesk/3_PacBio/logs"

mkdir -p "$LOG_DIR"

# =============================================================================
# LOAD MODULES
# =============================================================================
source /cluster/project/gdc/shared/stack/GDCstack.sh
module load minimap2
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
# REFERENCE MAPPING FUNCTIONS
# =============================================================================
get_reference() {
    local sample="$1"
    if [[ "$sample" == 3D7* ]]; then
        echo "${REF_DIR}/ST99CH_3D7.fa"
    elif [[ "$sample" == IPO323* ]]; then
        echo "${REF_DIR}/IPO323_nomt_no18.fa"
    elif [[ "$sample" == IR0126B* ]]; then
        echo "${REF_DIR}/IR01_26b.fa"
    elif [[ "$sample" == IR0148B* ]]; then
        echo "${REF_DIR}/IR01_48b.fa"
    elif [[ "$sample" == ISY92* ]]; then
        echo "${REF_DIR}/ISY92.fa"
    else
        echo "UNKNOWN"
    fi
}

get_mito_ref() {
    local sample="$1"
    if [[ "$sample" == 3D7* ]]; then
        echo "${MITO_DIR}/3D7_mito.fa"
    else
        echo "${MITO_DIR}/IPO323_mito.fa"
    fi
}

# =============================================================================
# GET THIS JOB'S SAMPLE
# =============================================================================
SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"
REFERENCE=$(get_reference "$SAMPLE")
MITO_REF=$(get_mito_ref "$SAMPLE")

SCAFF_DIR="${SCAFF_BASE}/${SAMPLE}/2_ragtag"
OUT_DIR="${SCAFF_BASE}/${SAMPLE}/diagnostics"
SCAFFOLDS="${SCAFF_DIR}/ragtag.scaffold.fasta"

mkdir -p "$OUT_DIR"

echo "======================================================"
echo "SLURM array task ID : $SLURM_ARRAY_TASK_ID"
echo "Sample              : $SAMPLE"
echo "Scaffolds           : $SCAFFOLDS"
echo "Reference           : $REFERENCE"
echo "Start time          : $(date)"
echo "======================================================"

# Sanity checks
if [[ ! -f "$SCAFFOLDS" || ! -s "$SCAFFOLDS" ]]; then
    echo "ERROR: Scaffold FASTA not found or empty: $SCAFFOLDS"
    echo "Has the cleanup+scaffold step completed for this sample?"
    exit 1
fi
if [[ "$REFERENCE" == "UNKNOWN" || ! -f "$REFERENCE" ]]; then
    echo "ERROR: Reference not found for sample: $SAMPLE"
    exit 1
fi

# =============================================================================
# STEP 1: EXTRACT UNPLACED CONTIGS
# RagTag writes unplaced contigs either to a dedicated file or
# leaves them in the main scaffold FASTA without a _RagTag suffix
# =============================================================================
echo ""
echo "--- Step 1: Extracting unplaced contigs ---"

UNPLACED_FA="${OUT_DIR}/unplaced.fa"

UNPLACED_RAGTAG="${SCAFF_DIR}/ragtag.scaffold.unplaced.fasta"
if [[ -f "$UNPLACED_RAGTAG" && -s "$UNPLACED_RAGTAG" ]]; then
    echo "  Using ragtag.scaffold.unplaced.fasta"
    cp "$UNPLACED_RAGTAG" "$UNPLACED_FA"
else
    # RagTag names placed chromosomes as <ref_chrom_name>_RagTag
    # Unplaced contigs keep their original ptg name but also get _RagTag appended
    # So we build an exclusion list from ref chrom names and extract everything else
    echo "  Building exclusion list from reference chromosome names"
    grep '^>' "$REFERENCE" \
        | sed 's/>//; s/ .*//' \
        | sed 's/$/_RagTag/' \
        > "${OUT_DIR}/ref_chrom_ragtag_names.txt"

    echo "  Extracting unplaced contigs (ptg*_RagTag not matching a ref chromosome)"
    seqkit grep -v -f "${OUT_DIR}/ref_chrom_ragtag_names.txt" "$SCAFFOLDS" \
        > "$UNPLACED_FA"
fi

NUNPLACED=$(grep -c '^>' "$UNPLACED_FA" || true)
echo "  Unplaced contigs found: $NUNPLACED"

if [[ "$NUNPLACED" -eq 0 ]]; then
    echo "  No unplaced contigs — nothing to diagnose for this sample."
    echo "  (This is a good result — all contigs were placed by RagTag)"
    exit 0
fi

# =============================================================================
# STEP 2: LENGTH SUMMARY
# Size class tells you upfront which contigs are worth trying to place
# vs which are too small for any tool to handle reliably
# =============================================================================
echo ""
echo "--- Step 2: Contig length summary ---"

seqkit fx2tab -l -n "$UNPLACED_FA" \
    | awk 'BEGIN { OFS="\t"; print "contig", "length_bp", "size_class" }
           {
             len = $2
             if      (len <   1000) cls = "<1kb    — likely artifact, ignore"
             else if (len <  10000) cls = "1-10kb  — short, hard to place"
             else if (len <  50000) cls = "10-50kb — medium"
             else if (len < 500000) cls = "50-500kb — large, should be placeable"
             else                   cls = ">500kb  — chromosome-scale"
             print $1, len, cls
           }' \
    | tee "${OUT_DIR}/length_summary.txt"

# =============================================================================
# STEP 3: TELOMERE SCAN
# TTAGGG / CCCTAA repeats on unplaced contigs = genuine chromosome ends
# RagTag cannot place these because they have no unique internal sequence
# to anchor against the reference — this is expected and correct behaviour
# >10 occurrences = confidently telomeric
# =============================================================================
echo ""
echo "--- Step 3: Telomere repeat scan ---"

seqkit fx2tab -s "$UNPLACED_FA" \
    | awk 'BEGIN { OFS="\t"; print "contig", "fwd_TTAGGG", "rev_CCCTAA", "total", "call" }
           {
             seq = toupper($2)
             fwd = 0; rev = 0
             s = seq
             while (match(s, /TTAGGG/)) { fwd++; s = substr(s, RSTART+1) }
             s = seq
             while (match(s, /CCCTAA/)) { rev++; s = substr(s, RSTART+1) }
             total = fwd + rev
             if      (total > 10) call = "TELOMERIC — chromosome end, correctly unplaced"
             else if (total >  2) call = "weak telomere signal"
             else                 call = "no telomere signal"
             print $1, fwd, rev, total, call
           }' \
    | tee "${OUT_DIR}/telomere_counts.txt"

# =============================================================================
# STEP 4: MAP UNPLACED CONTIGS TO FULL REFERENCE
# Even if RagTag refused to place a contig, minimap2 with asm5 preset
# will show the best reference hit — tells you which chromosome it belongs
# to and why RagTag may have rejected it (low identity, low mapq, etc.)
# --secondary=no keeps only the best hit per contig for clean interpretation
# =============================================================================
echo ""
echo "--- Step 4: Mapping unplaced contigs to reference ---"

minimap2 \
    -x asm5 \
    -t "$SLURM_CPUS_PER_TASK" \
    --secondary=no \
    "$REFERENCE" \
    "$UNPLACED_FA" \
    > "${OUT_DIR}/unplaced_vs_ref.paf" \
    2>/dev/null

# Parse PAF into readable table
# PAF fields: qname qlen qstart qend strand tname tlen tstart tend matches alnlen mapq
awk 'BEGIN {
    OFS="\t"
    print "contig", "contig_len", "ref_chrom", "ref_start", "ref_end", \
          "aln_len", "contig_cov_pct", "identity_pct", "mapq", "action"
}
{
    qname=$1; qlen=$2; qstart=$3; qend=$4
    tname=$6; tstart=$8; tend=$9
    matches=$10; alnlen=$11; mapq=$12
    identity = (alnlen > 0) ? (matches / alnlen) * 100 : 0
    cov      = (qlen   > 0) ? (alnlen  / qlen)   * 100 : 0

    if      (mapq >= 30 && identity >= 95) action = "RELAX --min-idy in ragtag scaffold"
    else if (mapq >= 20 && identity >= 85) action = "TRY ragtag patch or --min-idy 0.80"
    else if (mapq >= 1)                    action = "WEAK HIT — diverged or repeat-rich"
    else                                   action = "NO HIT — novel / mito / artifact"

    printf "%s\t%d\t%s\t%d\t%d\t%d\t%.1f\t%.1f\t%d\t%s\n",
        qname, qlen, tname, tstart, tend, alnlen, cov, identity, mapq, action
}' "${OUT_DIR}/unplaced_vs_ref.paf" \
    | tee "${OUT_DIR}/unplaced_vs_ref.txt"

# Count how many contigs had no hit at all
NOHIT=$(awk 'NR>1 && $10=="NO HIT — novel / mito / artifact"' \
    "${OUT_DIR}/unplaced_vs_ref.txt" | wc -l)
HIGHHIT=$(awk 'NR>1 && $10~/RELAX/' \
    "${OUT_DIR}/unplaced_vs_ref.txt" | wc -l)
MODHIT=$(awk 'NR>1 && $10~/TRY/' \
    "${OUT_DIR}/unplaced_vs_ref.txt" | wc -l)

echo "  High confidence hits (relax params) : $HIGHHIT"
echo "  Moderate hits (patch / lower idy)   : $MODHIT"
echo "  No reference hit                     : $NOHIT"

# =============================================================================
# STEP 5: CHECK FOR RESIDUAL MITO SEQUENCE
# Catches mito contigs that slipped through the separation step —
# common if the mito reference didn't cover all mito sequence,
# or if the 80% coverage threshold was too strict for a partial mito contig
# =============================================================================
echo ""
echo "--- Step 5: Residual mito check ---"

if [[ -f "$MITO_REF" ]]; then
    minimap2 \
        -x asm5 \
        -t "$SLURM_CPUS_PER_TASK" \
        --secondary=no \
        "$MITO_REF" \
        "$UNPLACED_FA" \
        > "${OUT_DIR}/unplaced_vs_mito.paf" \
        2>/dev/null

    NMITO=$(awk '$12 >= 20' "${OUT_DIR}/unplaced_vs_mito.paf" | wc -l)
    echo "  Contigs with mito hits (mapq>=20): $NMITO"

    if [[ "$NMITO" -gt 0 ]]; then
        echo "  WARNING — possible residual mito contigs:"
        awk '$12 >= 20 {
            printf "    %-30s -> %-20s mapq=%-3d alnlen=%d\n", $1, $6, $12, $11
        }' "${OUT_DIR}/unplaced_vs_mito.paf"
    fi
else
    echo "  Mito reference not found at $MITO_REF — skipping."
fi

# =============================================================================
# STEP 6: MISSING CHROMOSOME CHECK
# Compares chromosome names in the reference vs what RagTag actually placed
# A missing chromosome means zero contigs were placed there —
# distinct from unplaced contigs, which at least have a known reference hit
# =============================================================================
echo ""
echo "--- Step 6: Missing chromosome check ---"

REF_CHROMS=$(grep '^>' "$REFERENCE" | sed 's/>//; s/ .*//' | sort)

# Extract placed chromosome names by matching ref chrom names + _RagTag exactly
# This avoids false matches from ptg contig names which also end in _RagTag
PLACED_CHROMS=$(grep '^>' "$SCAFFOLDS" \
    | sed 's/>//' \
    | grep -Ff <(echo "$REF_CHROMS" | sed 's/$/_RagTag/') \
    | sed 's/_RagTag$//' \
    | sort -u)

NREF=$(echo "$REF_CHROMS" | wc -l)
NPLACED=$(echo "$PLACED_CHROMS" | wc -l)
echo "  Reference chromosomes  : $NREF"
echo "  Scaffolded chromosomes : $NPLACED"

MISSING=$(comm -23 \
    <(echo "$REF_CHROMS") \
    <(echo "$PLACED_CHROMS"))

if [[ -z "$MISSING" ]]; then
    echo "  All reference chromosomes represented — no missing chromosomes."
else
    echo "  MISSING chromosomes (zero contigs placed):"
    while IFS= read -r chrom; do
        CHROM_LEN=$(samtools faidx "$REFERENCE" "$chrom" 2>/dev/null \
            | grep -v '^>' | tr -d '\n' | wc -c)
        echo "    $chrom  (${CHROM_LEN} bp)"
    done <<< "$MISSING"
fi

# =============================================================================
# STEP 7: SUMMARY REPORT
# =============================================================================
REPORT="${OUT_DIR}/summary_report.txt"

{
echo "======================================================"
echo "UNPLACED CONTIG DIAGNOSTIC REPORT"
echo "Sample    : $SAMPLE"
echo "Date      : $(date)"
echo "======================================================"
echo ""
echo "Total unplaced contigs : $NUNPLACED"
echo ""
echo "=== LENGTH DISTRIBUTION ==="
cat "${OUT_DIR}/length_summary.txt"
echo ""
echo "=== TELOMERE STATUS ==="
cat "${OUT_DIR}/telomere_counts.txt"
echo ""
echo "=== REFERENCE ALIGNMENT ==="
cat "${OUT_DIR}/unplaced_vs_ref.txt"
echo ""
echo "=== MISSING CHROMOSOMES ==="
if [[ -z "$MISSING" ]]; then
    echo "None"
else
    echo "$MISSING"
fi
echo ""
echo "======================================================"
echo "ACTION SUMMARY"
echo "======================================================"
echo "  Contigs to try with relaxed --min-idy  : $HIGHHIT"
echo "  Contigs to try with ragtag patch        : $MODHIT"
echo "  Contigs with no reference hit           : $NOHIT"
echo "  (see unplaced_vs_ref.txt for per-contig detail)"
echo "======================================================"
} | tee "$REPORT"

echo ""
echo "All outputs in: $OUT_DIR"
echo "End time: $(date)"