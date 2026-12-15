#!/usr/bin/env bash
# =============================================================================
# 03_cleanup_scaffold_hic_array.sh
# SLURM array job: clean + classify Hi-C scaffolded parent assemblies
#
# Input  : YaHS-scaffolded FASTA from 02.5_yahs_hic.sh
#          (mito removed before YaHS; nuclear contigs only)
# Output : RagTag scaffold, classified unplaced contigs, report
#
# Samples: 4 Hi-C parent strains (array 0–3)
#
# Run order:
#   1. sbatch 02_hifiasm_array.sh          (Hi-C mode for parents)
#   2. sbatch 02.5_yahs_hic.sh             (YaHS scaffolding on raw contigs)
#   3. sbatch 03_cleanup_scaffold_hic_array.sh   (this script)
#
# Steps:
#   1 — Mito check      (mito removed in 02.5_yahs_hic.sh; re-verify here)
#   2 — RagTag scaffold (YaHS scaffolds → chromosome order + names)
#   3 — Classify unplaced contigs
#         · Composite RIP Index (CRI): detects RIP-mutated TEs
#         · GC content: corroborating AT-bias from RIP
#         · Intra-contig 21-mer complexity: tandem/multi-copy repeats
#         · Telomere density: TTAGGG global + terminal windows
#   4 — Strain-origin alignment (minimap2 vs reference)
#   5 — Report
#
# HiC marker (.hic_pipeline): written on first successful run.
# If old non-HiC output exists without this marker, all step dirs are
# auto-cleared so the script re-runs from YaHS input.
#
# Submit: sbatch 03_cleanup_scaffold_hic_array.sh
# =============================================================================

#SBATCH --job-name=cleanup_hic
#SBATCH --array=1-1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=1G           # 64 GB total; jellyfish + minimap2
#SBATCH --time=00:10:00
#SBATCH --output=/cluster/scratch/iglavinchesk/3_PacBio/logs/cleanup_hic_%A_%a.out
#SBATCH --error=/cluster/scratch/iglavinchesk/3_PacBio/logs/cleanup_hic_%A_%a.err

set -euo pipefail

# =============================================================================
# PATHS
# =============================================================================
ASM_BASE="/cluster/scratch/iglavinchesk/3_PacBio/1_assemblies"
OUT_DIR="/cluster/scratch/iglavinchesk/3_PacBio/2_scaffolded_clean_tests"
REF_DIR="/cluster/work/gdc/shared/p958/0_raw_data/2_RNAseq/2_reference_genomes/assemblies"
LOG_DIR="/cluster/scratch/iglavinchesk/3_PacBio/logs"
mkdir -p "$LOG_DIR"

# Mitochondrial reference — used only as a sanity check in step 1
# Adjust path if mito reference is stored elsewhere
MITO_REF="/cluster/scratch/iglavinchesk/2_RNAseq/2_reference_genomes/mito/IPO323_mito.fa"

# =============================================================================
# CLASSIFICATION THRESHOLDS
# =============================================================================
KMER_SIZE=21
RIP_THRESHOLD=0.5        # CRI ≥ this  → RIP-mutated TE
GC_THRESHOLD=0.45        # GC  ≤ this  → AT-biased (corroborates RIP)
COMPLEXITY_THRESHOLD=0.90 # distinct/total 21-mers ≤ this → repeat-rich
TELO_DENSITY_THRESHOLD=0.01  # TTAGGG density ≥ this  → telomeric (≥10/kb)
MIN_TELO_MOTIFS=5             # require ≥ N raw TTAGGG hits before density applies

# =============================================================================
# MODULES
# =============================================================================
source /cluster/project/gdc/shared/stack/GDCstack.sh
module load minimap2
module load bwa
module load samtools
module load seqkit
module load ragtag/2.1.0
module load jellyfish/2.2.7

# =============================================================================
# SAMPLES — Hi-C parent strains only
# =============================================================================
SAMPLES=(
    "IPO323_WT_parent"     # 0
    "IPO323_dim2_parent"   # 1
    "IR0126B_WT_parent"    # 2
    "IR0126B_dim2_parent.clean"  # 3
)

# =============================================================================
# REFERENCE LOOKUP
# =============================================================================
get_reference() {
    local sample="$1"
    if   [[ "$sample" == IPO323*  ]]; then echo "${REF_DIR}/IPO323_nomt_no18.fa"
    elif [[ "$sample" == IR0126B* ]]; then echo "${REF_DIR}/IR01_26b.fa"
    else echo "UNKNOWN"
    fi
}

# =============================================================================
# GET THIS JOB'S SAMPLE
# =============================================================================
SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"
REFERENCE=$(get_reference "$SAMPLE")
SAMPLEDIR="${OUT_DIR}/${SAMPLE}"
mkdir -p "$SAMPLEDIR"

# ── HiC pipeline marker ───────────────────────────────────────────────────────
# If a previous non-HiC run exists (no .hic_pipeline marker), wipe all step
# directories so we re-run everything from the YaHS-scaffolded input.
HIC_MARKER="${SAMPLEDIR}/.hic_pipeline"
if [[ -d "${SAMPLEDIR}/1_mito" && ! -f "$HIC_MARKER" ]]; then
    echo "Old non-HiC output detected — clearing all steps to re-run from YaHS input."
    rm -rf "${SAMPLEDIR}/1_mito" "${SAMPLEDIR}/2_ragtag" \
           "${SAMPLEDIR}/3_classified" "${SAMPLEDIR}/4_strain_origin" \
           "${SAMPLEDIR}/5_report"
fi

# Input: YaHS-scaffolded FASTA (mito already removed in 02.5_yahs_hic.sh)
P_CTG="${ASM_BASE}/${SAMPLE}/hic/yahs_scaffolds_final.fa"

echo "======================================================"
echo "SLURM array task ID : $SLURM_ARRAY_TASK_ID"
echo "Sample              : $SAMPLE"
echo "Input contigs       : $P_CTG  [YaHS scaffolded]"
echo "Reference           : $REFERENCE"
echo "Start time          : $(date)"
echo "======================================================"

# ── sanity checks ─────────────────────────────────────────────────────────────
[[ "$REFERENCE" == "UNKNOWN" || ! -f "$REFERENCE" ]] && {
    echo "ERROR: Reference not found: $REFERENCE"; exit 1
}
[[ ! -f "$P_CTG" || ! -s "$P_CTG" ]] && {
    echo "ERROR: YaHS scaffold not found or empty: $P_CTG"
    echo "       Run 02.5_yahs_hic.sh first."
    exit 1
}

N_YAHS_INPUT=$(grep -c '^>' "$P_CTG")
echo "Input scaffolds: $N_YAHS_INPUT"

# =============================================================================
# STEP 1: MITO CHECK
#
# Mito should have been removed before YaHS in 02.5_yahs_hic.sh.
# Re-verify here and segregate any that slipped through.
# If MITO_REF does not exist, skip the check and pass all contigs through.
# =============================================================================
echo ""
echo "--- Step 1: Mito check ---"

MITO_DIR="${SAMPLEDIR}/1_mito"
NUCLEAR_FA="${MITO_DIR}/nuclear.fa"
MITO_FA="${MITO_DIR}/mito.fa"
MITO_LIST="${MITO_DIR}/mito_contigs.txt"

if [[ -f "$NUCLEAR_FA" && -s "$NUCLEAR_FA" ]]; then
    echo "  [SKIP] Mito step already done."
else
    mkdir -p "$MITO_DIR"

    if [[ -f "$MITO_REF" && -s "$MITO_REF" ]]; then
        # Align each scaffold vs mito reference; flag those with ≥80% query coverage
        # PAF cols: 1=qname 2=qlen 7=tlen 8=tstart 9=tend 10=matches 11=alnlen
        #
        # Criterion: identity ≥ 90%  AND  contig covers ≥ 3% of the mito reference.
        #
        # Why reference-side coverage rather than query-side:
        #   - True mito fragments each account for a distinct slice of the ~44 kb
        #     mito genome (≥ ~3 kb = ~7% for 14 fragments).
        #   - NUMTs (nuclear copies of mito DNA) are typically < 500 bp and cover
        #     < 1% of the mito reference — safely below the 3% threshold.
        #   - Query-side coverage (e.g. ≥40%) could still catch a large NUMT on a
        #     short scaffold; reference-side coverage is the more principled gate.
        #
        # A single PAF record spans tstart–tend; for fragmented/multi-alignment
        # contigs we take the record with the largest reference span per query.
        minimap2 -x asm5 -t "$SLURM_CPUS_PER_TASK" \
            "$MITO_REF" "$P_CTG" \
            2>> "${LOG_DIR}/mito_check_${SAMPLE}.log" \
        |awk '
            $11 > 0 && $10/$11 >= 0.90 {
                q_span = ($4 - $3) / $2    # fraction of query covered by this alignment
                r_span = ($9 - $8) / $7    # fraction of mito reference covered
                if (r_span > best_r[$1]) {
                    best_r[$1] = r_span
                    best_q[$1] = q_span
                }
            }
            END {
                for (q in best_r)
                    if (best_r[q] >= 0.03 && best_q[q] >= 0.50) print q
            }' \
        | sort -u > "$MITO_LIST"

        N_MITO=$(wc -l < "$MITO_LIST")
        echo "  Mito contigs detected: $N_MITO (expected 0 — already removed)"

        seqkit grep -v -f "$MITO_LIST" "$P_CTG" > "$NUCLEAR_FA"
        seqkit grep    -f "$MITO_LIST" "$P_CTG" > "$MITO_FA"

        [[ "$N_MITO" -gt 0 ]] && \
            echo "  WARNING: $N_MITO mito contig(s) found and removed — check 02.5_yahs_hic.sh"
    else
        echo "  MITO_REF not found ($MITO_REF) — skipping check, using all contigs."
        cp "$P_CTG" "$NUCLEAR_FA"
        touch "$MITO_LIST"
        touch "$MITO_FA"
    fi

    N_NUCLEAR=$(grep -c '^>' "$NUCLEAR_FA")
    echo "  Nuclear scaffolds: $N_NUCLEAR"
fi

# =============================================================================
# STEP 2: RAGTAG SCAFFOLDING
# Maps YaHS scaffolds onto the strain reference → chromosome order + names.
# Unplaced scaffolds (not mapped) are carried through for classification.
# =============================================================================
echo ""
echo "--- Step 2: RagTag scaffolding ---"

RAGTAG_DIR="${SAMPLEDIR}/2_ragtag"
SCAFFOLD_FA="${RAGTAG_DIR}/ragtag.scaffold.fasta"

if [[ -f "$SCAFFOLD_FA" && -s "$SCAFFOLD_FA" ]]; then
    echo "  [SKIP] RagTag output already exists."
else
    mkdir -p "$RAGTAG_DIR"
    echo "  Start: $(date)"
    ragtag.py scaffold \
        "$REFERENCE" \
        "$NUCLEAR_FA" \
        -o "$RAGTAG_DIR" \
        -t "$SLURM_CPUS_PER_TASK" \
        -u \
        2>> "${LOG_DIR}/ragtag_${SAMPLE}.log"
    echo "  Done: $(date)"
fi

[[ ! -s "$SCAFFOLD_FA" ]] && {
    echo "ERROR: RagTag scaffold missing or empty: $SCAFFOLD_FA"; exit 1
}

# Build chromosome name list from the REFERENCE FASTA (not from scaffold suffix).
# RagTag names each placed pseudo-molecule {reference_chrom_name}_RagTag.
# Using the reference as ground truth avoids the ambiguity of RagTag
# appending _RagTag to ALL sequences (including unplaced ones) in some versions.
REF_CHROM_LIST="${RAGTAG_DIR}/ref_chrom_ragtag_names.txt"
if [[ ! -f "$REF_CHROM_LIST" ]]; then
    grep '^>' "$REFERENCE" | sed 's/>//;s/ .*//' \
        | awk '{print $0 "_RagTag"}' > "$REF_CHROM_LIST"
fi

N_REF_CHR=$(wc -l < "$REF_CHROM_LIST")
# Count how many reference chromosomes were actually placed in this assembly
N_CHR=$(comm -12 \
    <(sort "$REF_CHROM_LIST") \
    <(grep '^>' "$SCAFFOLD_FA" | sed 's/>//;s/ .*//' | sort) \
    | wc -l)
N_SCAFFOLD=$(grep -c '^>' "$SCAFFOLD_FA")
N_UNP_TOTAL=$(( N_SCAFFOLD - N_CHR ))
echo "  Reference chromosomes : $N_REF_CHR"
echo "  Placed in assembly    : $N_CHR"
echo "  Unplaced contigs      : $N_UNP_TOTAL"

# =============================================================================
# STEP 3: CLASSIFY UNPLACED CONTIGS
#
# Per-contig metrics:
#   rip_index  : Composite RIP Index  (TpA/ApT) − (CpA+TpG)/(ApC+GpT)
#                CRI ≥ RIP_THRESHOLD → RIP-mutated repetitive element
#   gc_content : fraction G+C  (RIP lowers this below 0.45)
#   complexity  : distinct KMER_SIZE-mers / total KMER_SIZE-mers within the contig
#                 low → repeat-rich internally (works even when repeats are RIP-diverged)
#   ttaggg_per_kb : TTAGGG + CCCTAA density across whole contig
#   left/right_telo_density : density in terminal 500 bp windows
#
# Classification (priority order):
#   TELOMERIC   global density ≥ TELO_DENSITY_THRESHOLD AND raw count ≥ MIN_TELO_MOTIFS
#   REPETITIVE  RIP signature (CRI ≥ threshold OR GC ≤ threshold) OR
#               internally repeat-rich (complexity ≤ COMPLEXITY_THRESHOLD)
#   ALT_CHROM   telomere at both ends (potential alternative chromosome fragment)
#   UNIQUE      none of the above
#
# TSV columns:
#   contig | length | rip_index | gc_content | complexity |
#   ttaggg_per_kb | left_telo_density | right_telo_density | class
# =============================================================================
echo ""
echo "--- Step 3: Classify unplaced contigs ---"

CLASS_DIR="${SAMPLEDIR}/3_classified"
UNPLACED_NAMES="${CLASS_DIR}/unplaced_names.txt"
UNPLACED_FA="${CLASS_DIR}/unplaced.fa"
CLASS_TSV="${CLASS_DIR}/unplaced_classification.tsv"

if [[ -f "$CLASS_TSV" ]]; then
    echo "  [SKIP] Classification already done."
else
    mkdir -p "$CLASS_DIR"

    # Extract unplaced contig names: everything in the scaffold FASTA that is
    # NOT one of the reference chromosomes (exact fixed-string match).
    # This is robust regardless of whether RagTag appends _RagTag to all
    # sequences or only to placed ones.
    grep '^>' "$SCAFFOLD_FA" | sed 's/>//;s/ .*//' \
        | grep -Fxvf "$REF_CHROM_LIST" > "$UNPLACED_NAMES" || true

    N_UNP=$(wc -l < "$UNPLACED_NAMES")
    echo "  Unplaced contigs to classify: $N_UNP"

    # Write header
    printf "contig\tlength\trip_index\tgc_content\tcomplexity\tttaggg_per_kb\tleft_telo_density\tright_telo_density\tclass\n" \
        > "$CLASS_TSV"

    if [[ "$N_UNP" -eq 0 ]]; then
        echo "  No unplaced contigs — classification complete."
    else
        # Extract unplaced FASTA for later steps
        seqkit grep -f "$UNPLACED_NAMES" "$SCAFFOLD_FA" > "$UNPLACED_FA"

        TMPDIR_JF="${CLASS_DIR}/jf_tmp"
        mkdir -p "$TMPDIR_JF"
        WIN=500   # terminal window size for telomere density
        while read -r ctg; do
            # ── Extract contig to a temp FASTA file ──────────────────────────
            # All subsequent tools read from the file — no large bash variables.
            # This avoids two failure modes:
            #   1. awk -v seq="..." hits Linux ARG_MAX (~2 MB) for large scaffolds
            #   2. jellyfish hangs when given /dev/stdin because it tries to
            #      seek/stat the input to size its hash table; pipes are not seekable
            CTG_FA="${TMPDIR_JF}/${ctg}.ctg.fa"
            awk -v id="$ctg" '
                /^>/ { split(substr($0,2), a, " "); p=(a[1]==id); if(p) print; next }
                p    { print }
            ' "$UNPLACED_FA" > "$CTG_FA"

            # Length from file (awk sums line lengths, skipping header)
            LEN=$(awk '!/^>/ { l += length($0) } END { print l+0 }' "$CTG_FA")

            # ── Composite RIP Index + GC ─────────────────────────────────────
            # awk reads the FASTA line by line; carries last character across
            # line breaks so dinucleotides at line boundaries are counted.
            read RIP GC < <(awk '
                /^>/ { next }
                {
                    for (i = 1; i <= length($0); i++) {
                        c = toupper(substr($0, i, 1))
                        if (c == "G" || c == "C") gc++
                        n++
                        if (prev != "") {
                            di = prev c
                            if      (di == "TA") TA++
                            else if (di == "AT") AT++
                            else if (di == "CA") CA++
                            else if (di == "TG") TG++
                            else if (di == "AC") AC++
                            else if (di == "GT") GT++
                        }
                        prev = c
                    }
                }
                END {
                    PI = (AT > 0) ? TA/AT : 0
                    SI = (AC+GT > 0) ? (CA+TG)/(AC+GT) : 0
                    printf "%.4f %.4f\n", PI-SI, (n>0) ? gc/n : 0.5
                }
            ' "$CTG_FA")

            # ── Intra-contig k-mer complexity (jellyfish on temp file) ───────
            # jellyfish is given a real file, not /dev/stdin, so it can stat()
            # the input without hanging.
            CTG_JF="${TMPDIR_JF}/${ctg}.jf"
            if [[ "$LEN" -ge $(( KMER_SIZE * 2 )) ]]; then
                jellyfish count \
                    -m "$KMER_SIZE" -s 2M -C \
                    -o "$CTG_JF" "$CTG_FA" 2>/dev/null || true

                COMPLEXITY=$(jellyfish stats "$CTG_JF" 2>/dev/null \
                    | awk '/^Distinct/{ d=$2 } /^Total/{ t=$2 }
                           END { printf "%.4f", (t>0) ? d/t : 1.0 }')
                COMPLEXITY="${COMPLEXITY:-1.0000}"
            else
                COMPLEXITY="1.0000"
            fi
            rm -f "$CTG_JF"

            # ── Telomere density — global ────────────────────────────────────
            # grep reads directly from the file; no large bash variable needed
            TTAGGG_RAW=$(grep -v '^>' "$CTG_FA" | tr -d '\n' \
                | grep -oiE '(TTAGGG|CCCTAA)' | wc -l || echo 0)

            TTAGGG_PER_KB=$(awk -v t="$TTAGGG_RAW" -v l="$LEN" \
                'BEGIN { printf "%.4f", (l>0) ? t*1000/l : 0 }')
            DENSITY=$(awk -v t="$TTAGGG_RAW" -v l="$LEN" \
                'BEGIN { printf "%.6f", (l>0) ? t/l : 0 }')

            # ── Telomere density — terminal windows ──────────────────────────
            # awk extracts first/last WIN bp without loading the whole sequence
            # into a bash variable; the 500-bp strings are safe as variables.
            LEFT_SEQ=$(grep -v '^>' "$CTG_FA" | tr -d '\n' | tr '[:lower:]' '[:upper:]' \
                | cut -c1-${WIN})
            RIGHT_SEQ=$(grep -v '^>' "$CTG_FA" | tr -d '\n' | tr '[:lower:]' '[:upper:]' \
                | rev | cut -c1-${WIN} | rev)

            LEFT_HIT=$(echo "$LEFT_SEQ" \
                | grep -oiE '(TTAGGG|CCCTAA)' | wc -l 2>/dev/null || echo 0)
            RIGHT_HIT=$(echo "$RIGHT_SEQ" \
                | grep -oiE '(TTAGGG|CCCTAA)' | wc -l 2>/dev/null || echo 0)
            LEFT_LEN="${#LEFT_SEQ}"
            RIGHT_LEN="${#RIGHT_SEQ}"

            LEFT_DENSITY=$(awk -v h="$LEFT_HIT" -v l="$LEFT_LEN" \
                'BEGIN { printf "%.6f", (l>0) ? h/l : 0 }')
            RIGHT_DENSITY=$(awk -v h="$RIGHT_HIT" -v l="$RIGHT_LEN" \
                'BEGIN { printf "%.6f", (l>0) ? h/l : 0 }')

            rm -f "$CTG_FA"

            # ── Classification ───────────────────────────────────────────────
            CLASS=$(awk \
                -v rip="$RIP"          -v gc="$GC"            \
                -v cplx="$COMPLEXITY"  -v d="$DENSITY"        \
                -v ld="$LEFT_DENSITY"  -v rd="$RIGHT_DENSITY" \
                -v n_telo="$TTAGGG_RAW" \
                -v tt="$TELO_DENSITY_THRESHOLD" \
                -v min_t="$MIN_TELO_MOTIFS" \
                -v rt="$RIP_THRESHOLD" \
                -v gt="$GC_THRESHOLD"  \
                -v ct="$COMPLEXITY_THRESHOLD" \
                'BEGIN {
                    is_rip       = (rip+0 >= rt+0) || (gc+0 <= gt+0)
                    is_rep_rich  = (cplx+0 <= ct+0)
                    has_telo_raw = (n_telo+0 >= min_t+0)

                    # Global telomeric: dense TTAGGG across whole contig
                    if (has_telo_raw && d+0 >= tt+0) {
                        print "TELOMERIC"
                    # RIP-mutated or internally repetitive
                    } else if (is_rip || is_rep_rich) {
                        print "REPETITIVE"
                    # Telomere at both termini → alternative chromosome end fragment
                    } else if (has_telo_raw && ld+0 >= tt+0 && rd+0 >= tt+0) {
                        print "ALT_CHROM"
                    # Not obviously repeat-rich or telomeric
                    } else {
                        print "UNIQUE"
                    }
                }')

            printf "%s\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
                "$ctg" "$LEN" "$RIP" "$GC" "$COMPLEXITY" \
                "$TTAGGG_PER_KB" "$LEFT_DENSITY" "$RIGHT_DENSITY" "$CLASS" \
                >> "$CLASS_TSV"

            echo "  ${ctg}  len=${LEN}  RIP=${RIP}  GC=${GC}  cplx=${COMPLEXITY}  telo=${TTAGGG_PER_KB}/kb  → ${CLASS}"

        done < "$UNPLACED_NAMES"

        rm -rf "$TMPDIR_JF"
    fi
fi

# =============================================================================
# STEP 4: STRAIN-ORIGIN ALIGNMENT
# Map each UNIQUE and ALT_CHROM unplaced contig back against the reference
# to determine coverage and potential homology.
# =============================================================================
echo ""
echo "--- Step 4: Strain-origin alignment ---"

ORIGIN_DIR="${SAMPLEDIR}/4_strain_origin"
ORIGIN_TSV="${ORIGIN_DIR}/strain_origin.tsv"

if [[ -f "$ORIGIN_TSV" ]]; then
    echo "  [SKIP] Strain-origin table already exists."
else
    mkdir -p "$ORIGIN_DIR"

    # Collect contigs to align (UNIQUE + ALT_CHROM)
    QUERY_LIST="${ORIGIN_DIR}/query_contigs.txt"
    awk -F'\t' 'NR>1 && ($9=="UNIQUE" || $9=="ALT_CHROM") { print $1 }' \
        "$CLASS_TSV" > "$QUERY_LIST" 2>/dev/null || touch "$QUERY_LIST"

    N_QUERY=$(wc -l < "$QUERY_LIST")
    echo "  Contigs to align: $N_QUERY (UNIQUE + ALT_CHROM)"

    printf "contig\tclass\tref_hit\tquery_cov\tidentity\n" > "$ORIGIN_TSV"

    if [[ "$N_QUERY" -gt 0 && -f "$UNPLACED_FA" && -s "$UNPLACED_FA" ]]; then
        QUERY_FA="${ORIGIN_DIR}/query.fa"
        seqkit grep -f "$QUERY_LIST" "$UNPLACED_FA" > "$QUERY_FA"

        # minimap2 asm-to-ref alignment; PAF format
        minimap2 -x asm5 -t "$SLURM_CPUS_PER_TASK" \
            "$REFERENCE" "$QUERY_FA" \
            2>> "${LOG_DIR}/origin_minimap2_${SAMPLE}.log" \
        | awk 'BEGIN { OFS="\t" }
               {
                   qname=$1; qlen=$2; matches=$10; alnlen=$11; target=$6
                   qcov = (qlen>0) ? matches/qlen : 0
                   id   = (alnlen>0) ? matches/alnlen : 0
                   # keep best hit per query (highest qcov × id)
                   score = qcov * id
                   if (score > best[qname]) {
                       best[qname]  = score
                       hit[qname]   = target
                       cov[qname]   = qcov
                       ident[qname] = id
                   }
               }
               END {
                   for (q in best)
                       printf "%s\t%s\t%.4f\t%.4f\n", q, hit[q], cov[q], ident[q]
               }' > "${ORIGIN_DIR}/aln_tmp.tsv"

        # Merge alignment results with class; emit one row per query contig
        while read -r ctg; do
            cls=$(awk -F'\t' -v c="$ctg" '$1==c{print $9}' "$CLASS_TSV")
            row=$(awk -F'\t' -v c="$ctg" '$1==c{print}' "${ORIGIN_DIR}/aln_tmp.tsv")
            if [[ -n "$row" ]]; then
                ref_hit=$(echo "$row" | awk -F'\t' '{print $2}')
                qcov=$(echo "$row"    | awk -F'\t' '{printf "%.4f", $3}')
                ident=$(echo "$row"   | awk -F'\t' '{printf "%.4f", $4}')
            else
                ref_hit="no_hit"; qcov="NA"; ident="NA"
            fi
            printf "%s\t%s\t%s\t%s\t%s\n" \
                "$ctg" "$cls" "$ref_hit" "$qcov" "$ident" >> "$ORIGIN_TSV"
        done < "$QUERY_LIST"

        rm -f "${ORIGIN_DIR}/aln_tmp.tsv" "$QUERY_FA"
    fi

    echo "  Done."
fi

# =============================================================================
# STEP 5: REPORT
# =============================================================================
echo ""
echo "--- Step 5: Report ---"

REPORT_DIR="${SAMPLEDIR}/5_report"
REPORT="${REPORT_DIR}/assembly_report.txt"

if [[ -f "$REPORT" ]]; then
    echo "  [SKIP] Report already exists."
else
    mkdir -p "$REPORT_DIR"

    N_SCAFFOLD=$(grep -c '^>' "$SCAFFOLD_FA")
    N_UNP_TOTAL=$(( N_SCAFFOLD - N_CHR ))

    # Classification breakdown (columns: 1=contig … 9=class)
    N_TELO=$(awk -F'\t' 'NR>1 && $9=="TELOMERIC"'  "$CLASS_TSV" 2>/dev/null | wc -l || echo 0)
    N_REPT=$(awk -F'\t' 'NR>1 && $9=="REPETITIVE"' "$CLASS_TSV" 2>/dev/null | wc -l || echo 0)
    N_ALT=$(awk -F'\t'  'NR>1 && $9=="ALT_CHROM"'  "$CLASS_TSV" 2>/dev/null | wc -l || echo 0)
    N_UNIQ=$(awk -F'\t' 'NR>1 && $9=="UNIQUE"'     "$CLASS_TSV" 2>/dev/null | wc -l || echo 0)

    {
        echo "======================================================"
        echo "ASSEMBLY REPORT: ${SAMPLE}  [Hi-C scaffolded → RagTag]"
        echo "Generated       : $(date)"
        echo "======================================================"
        echo ""
        printf "  %-32s %d\n" "YaHS input scaffolds:"    "$N_YAHS_INPUT"
        printf "  %-32s %d\n" "RagTag total sequences:"  "$N_SCAFFOLD"
        printf "  %-32s %d\n" "Chromosomes placed:"       "$N_CHR"
        printf "  %-32s %d\n" "Unplaced contigs:"         "$N_UNP_TOTAL"
        echo ""
        echo "  Unplaced contig classification:"
        printf "    %-20s %d\n" "TELOMERIC:"  "$N_TELO"
        printf "    %-20s %d\n" "REPETITIVE:" "$N_REPT"
        printf "    %-20s %d\n" "ALT_CHROM:"  "$N_ALT"
        printf "    %-20s %d\n" "UNIQUE:"     "$N_UNIQ"
        echo ""
        echo "  Thresholds used:"
        printf "    %-30s %.2f\n" "RIP_THRESHOLD (CRI):"      "$RIP_THRESHOLD"
        printf "    %-30s %.2f\n" "GC_THRESHOLD:"              "$GC_THRESHOLD"
        printf "    %-30s %.2f\n" "COMPLEXITY_THRESHOLD:"      "$COMPLEXITY_THRESHOLD"
        printf "    %-30s %.4f  (≥ %.0f/kb)\n" \
            "TELO_DENSITY_THRESHOLD:" "$TELO_DENSITY_THRESHOLD" \
            "$(awk -v t="$TELO_DENSITY_THRESHOLD" 'BEGIN{printf "%.0f",t*1000}')"
        echo ""

        if [[ -f "$CLASS_TSV" && $(wc -l < "$CLASS_TSV") -gt 1 ]]; then
            echo "  Classification signal breakdown:"
            printf "  %-35s %7s %7s %7s %10s %s\n" \
                "contig" "RIP" "GC" "cplx" "telo/kb" "class"
            printf "  %s\n" "$(printf '─%.0s' {1..80})"
            tail -n +2 "$CLASS_TSV" \
            | sort -t$'\t' -k9,9 -k2,2rn \
            | awk -F'\t' '{
                printf "  %-35s %7s %7s %7s %10s %s\n",
                    $1, $3, $4, $5, $6, $9
            }'
        fi

        echo ""
        echo "  Output files:"
        echo "    Assembly   : $SCAFFOLD_FA"
        echo "    Classes    : $CLASS_TSV"
        echo "    Origin     : $ORIGIN_TSV"
        echo "    Mito       : $MITO_FA"
        echo "======================================================"
    } | tee "$REPORT"
fi

# ── Mark as Hi-C pipeline output (written once, checked at the top next run) ─
touch "$HIC_MARKER"

echo ""
echo "======================================================"
echo "Done  : $SAMPLE"
echo "End   : $(date)"
echo "======================================================"
