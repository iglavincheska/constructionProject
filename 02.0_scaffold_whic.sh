#!/usr/bin/env bash
# =============================================================================
# 02.5_yahs_hic.sh
# SLURM array job: Hi-C scaffolding (YaHS) on raw hifiasm contigs
#
# Run AFTER 02_hifiasm_array.sh, BEFORE 03_cleanup_scaffold_hic_array.sh.
# Only for the 4 parent samples with Hi-C data.
#
# Pipeline order:
#   02_hifiasm_array.sh   →  p_ctg.fa  (raw contigs, no N-gaps)
#   02.5_yahs_hic.sh      →  mito removal → YaHS scaffolds nuclear contigs
#   03_cleanup_hic_...sh  →  RagTag scaffolds YaHS output against reference
#
# Why mito removal before YaHS?
#   Hi-C reads come from nuclear chromatin; mito DNA is not cross-linked.
#   Mito contigs in the input confuse YaHS contig error correction and produce
#   spurious mito scaffolds in the output (~47 for IPO323_WT without removal).
#
# Steps:
#   0 — Mito removal (minimap2, reference-side coverage ≥3% at ≥90% identity)
#   1 — BWA index + samtools faidx nuclear.fa
#   2 — Map Hi-C replicates (bwa mem -5SP -T0, filter, sort) → merge BAMs
#   3 — YaHS scaffolding (contig EC on — raw contigs, no N-gaps)
#
# Submit: sbatch 02.5_yahs_hic.sh
# =============================================================================

#SBATCH --job-name=yahs_hic
#SBATCH --array=1-1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=4G           # 64 GB total; BWA mapping is memory hungry
#SBATCH --time=05:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/3_PacBio/logs/yahs_%A_%a.out
#SBATCH --error=/cluster/scratch/iglavinchesk/3_PacBio/logs/yahs_%A_%a.err

set -euo pipefail

# =============================================================================
# PATHS
# =============================================================================
ASSEMBLY_DIR="/cluster/scratch/iglavinchesk/3_PacBio/1_assemblies"
HIC_ROOT="/cluster/work/gdc/shared/p958/0_raw_data/1_HiC/HiC"
BMK_DIR="${HIC_ROOT}/BMK_DATA_20240806153050_1/Data"
LOG_DIR="/cluster/scratch/iglavinchesk/3_PacBio/logs"
REF_DIR="/cluster/work/gdc/shared/p958/0_raw_data/2_RNAseq/2_reference_genomes/assemblies"
MITO_REF="/cluster/scratch/iglavinchesk/2_RNAseq/2_reference_genomes/mito/IPO323_mito.fa"   # conserved enough to use for all 4 samples
mkdir -p "$LOG_DIR"

# =============================================================================
# RESTRICTION ENZYME  (Biomarker fungi kit: DpnII, DdeI, HinfI, MseI)
# =============================================================================
HICENZ="GATC,CTNAG,GANTC,TTAA"

# =============================================================================
# MODULES
# =============================================================================
source /cluster/project/gdc/shared/stack/GDCstack.sh
module load minimap2
module load bwa
module load samtools
module load seqkit
module load yahs/1.2.2

# =============================================================================
# SAMPLES  (must match entries in 02_hifiasm_array.sh SAMPLES array)
# =============================================================================
SAMPLES=(
    "IPO323_WT_parent"            # 0
    "IPO323_dim2_parent"          # 1
    "IR0126B_WT_parent"           # 2
    "IR0126B_dim2_parent.clean"   # 3
)

# =============================================================================
# Hi-C FILE LOOKUP
# =============================================================================
get_hic_files() {
    local sample="$1"
    local -n _r1s="$2"
    local -n _r2s="$3"

    case "$sample" in
        "IPO323_WT_parent")
            _r1s=(
                "${HIC_ROOT}/IPO323_R1_CA490-ZX01-010001_1.fq.gz"
                "${BMK_DIR}/Unknown_CA490-ZX01-010002_good_1.fq.gz"
            )
            _r2s=(
                "${HIC_ROOT}/IPO323_R1_CA490-ZX01-010001_2.fq.gz"
                "${BMK_DIR}/Unknown_CA490-ZX01-010002_good_2.fq.gz"
            )
            ;;
        "IPO323_dim2_parent")
            _r1s=(
                "${BMK_DIR}/Unknown_CA490-ZX01-010003_good_1.fq.gz"
                "${BMK_DIR}/Unknown_CA490-ZX01-010004_good_1.fq.gz"
            )
            _r2s=(
                "${BMK_DIR}/Unknown_CA490-ZX01-010003_good_2.fq.gz"
                "${BMK_DIR}/Unknown_CA490-ZX01-010004_good_2.fq.gz"
            )
            ;;
        "IR0126B_WT_parent")
            _r1s=(
                "${BMK_DIR}/Unknown_CA490-ZX01-010005_good_1.fq.gz"
                "${BMK_DIR}/Unknown_CA490-ZX01-010006_good_1.fq.gz"
            )
            _r2s=(
                "${BMK_DIR}/Unknown_CA490-ZX01-010005_good_2.fq.gz"
                "${BMK_DIR}/Unknown_CA490-ZX01-010006_good_2.fq.gz"
            )
            ;;
        "IR0126B_dim2_parent.clean")
            _r1s=(
                "${BMK_DIR}/Unknown_CA490-ZX01-010007_good_1.fq.gz"
                "${BMK_DIR}/Unknown_CA490-ZX01-010008_good_1.fq.gz"
            )
            _r2s=(
                "${BMK_DIR}/Unknown_CA490-ZX01-010007_good_2.fq.gz"
                "${BMK_DIR}/Unknown_CA490-ZX01-010008_good_2.fq.gz"
            )
            ;;
        *)
            echo "ERROR: No Hi-C files defined for sample: $sample"
            exit 1
            ;;
    esac
}

# =============================================================================
# GET THIS JOB'S SAMPLE
# =============================================================================
SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"
ASM_DIR="${ASSEMBLY_DIR}/${SAMPLE}/hifiasm"
HIC_DIR="${ASSEMBLY_DIR}/${SAMPLE}/hic"
mkdir -p "$HIC_DIR"

P_CTG="${ASM_DIR}/${SAMPLE}.p_ctg.fa"
NUCLEAR_FA="${HIC_DIR}/nuclear.fa"
MITO_FA="${HIC_DIR}/mito.fa"
MITO_LIST="${HIC_DIR}/mito_contigs.txt"
HIC_BAM="${HIC_DIR}/hic_merged.bam"
YAHS_PREFIX="${HIC_DIR}/yahs"
YAHS_FA="${HIC_DIR}/yahs_scaffolds_final.fa"

HIC_R1S=(); HIC_R2S=()
get_hic_files "$SAMPLE" HIC_R1S HIC_R2S
N_REPS="${#HIC_R1S[@]}"

echo "======================================================"
echo "SLURM array task ID : $SLURM_ARRAY_TASK_ID"
echo "Sample              : $SAMPLE"
echo "Input contigs       : $P_CTG"
echo "Hi-C replicates     : $N_REPS"
echo "Restriction enzyme  : $HICENZ"
echo "Start time          : $(date)"
echo "======================================================"

# ── sanity checks ─────────────────────────────────────────────────────────────
[[ ! -s "$P_CTG" ]] && {
    echo "ERROR: hifiasm p_ctg.fa not found or empty: $P_CTG"
    echo "       Run 02_hifiasm_array.sh first."
    exit 1
}
for i in "${!HIC_R1S[@]}"; do
    [[ ! -f "${HIC_R1S[$i]}" ]] && { echo "ERROR: Hi-C R1 rep $i not found: ${HIC_R1S[$i]}"; exit 1; }
    [[ ! -f "${HIC_R2S[$i]}" ]] && { echo "ERROR: Hi-C R2 rep $i not found: ${HIC_R2S[$i]}"; exit 1; }
done

# Skip if fully complete
if [[ -f "$YAHS_FA" && -s "$YAHS_FA" ]]; then
    echo "[SKIP] YaHS output already exists: $YAHS_FA"
    echo "       Proceed with 03_cleanup_scaffold_hic_array.sh"
    exit 0
fi

N_CTGS_BEFORE=$(grep -c '^>' "$P_CTG")
echo "  Input contigs: $N_CTGS_BEFORE"

# =============================================================================
# STEP 0: MITO REMOVAL
#
# Criterion: identity ≥ 90%  AND  contig covers ≥ 3% of the mito reference.
#   - True mito fragments each cover a distinct slice of the ~44 kb mito
#     genome. Even a highly fragmented mito assembly produces pieces of
#     ≥ 3 kb = ~7% of the reference per contig.
#   - NUMTs (nuclear mito insertions) are typically < 500 bp → < 1% reference
#     coverage → safely below the 3% threshold.
# =============================================================================
echo ""
echo "--- Step 0: Mito removal ---"

if [[ -f "$NUCLEAR_FA" && -s "$NUCLEAR_FA" ]]; then
    echo "  [SKIP] Mito removal already done."
    N_NUCLEAR=$(grep -c '^>' "$NUCLEAR_FA")
    N_MITO=$(grep -c '^>' "$MITO_FA" 2>/dev/null || echo 0)
    echo "  Nuclear contigs: $N_NUCLEAR  |  Mito removed: $N_MITO"
else
    if [[ ! -f "$MITO_REF" || ! -s "$MITO_REF" ]]; then
        echo "  WARNING: Mito reference not found ($MITO_REF) — skipping removal, using all contigs."
        cp "$P_CTG" "$NUCLEAR_FA"
        touch "$MITO_FA" "$MITO_LIST"
        N_MITO=0
    else
        minimap2 -x asm5 -t "$SLURM_CPUS_PER_TASK" \
            "$MITO_REF" "$P_CTG" \
            2>> "${LOG_DIR}/mito_remove_${SAMPLE}.log" \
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
        echo "  Mito contigs identified: $N_MITO"

        if [[ "$N_MITO" -gt 0 ]]; then
            seqkit grep    -f "$MITO_LIST" "$P_CTG" > "$MITO_FA"
            seqkit grep -v -f "$MITO_LIST" "$P_CTG" > "$NUCLEAR_FA"
        else
            cp "$P_CTG" "$NUCLEAR_FA"
            touch "$MITO_FA"
        fi
    fi

    N_NUCLEAR=$(grep -c '^>' "$NUCLEAR_FA")
    echo "  Nuclear contigs: $N_NUCLEAR  (removed $N_MITO mito contig(s))"
fi

# =============================================================================
# STEP 1: INDEX NUCLEAR ASSEMBLY
# =============================================================================
echo ""
echo "--- Step 1: Index nuclear assembly ---"

if [[ ! -f "${NUCLEAR_FA}.bwt" ]]; then
    bwa index "$NUCLEAR_FA"
    echo "  BWA index done: $(date)"
else
    echo "  BWA index already exists, skipping."
fi

[[ ! -f "${NUCLEAR_FA}.fai" ]] && samtools faidx "$NUCLEAR_FA"
echo "  samtools faidx done."

# =============================================================================
# STEP 2: MAP Hi-C READS — 2 REPLICATES, THEN MERGE
# =============================================================================
echo ""
echo "--- Step 2: Map Hi-C reads ($N_REPS replicates) ---"

REP_BAMS=()
for i in "${!HIC_R1S[@]}"; do
    REP_BAM="${HIC_DIR}/hic_rep${i}.bam"
    REP_BAMS+=("$REP_BAM")

    if [[ -f "$REP_BAM" && -s "$REP_BAM" ]]; then
        echo "  Rep $i: BAM already exists, skipping."
        continue
    fi

    echo "  Rep $i: mapping start $(date)"
    bwa mem \
        -5SP -T0 \
        -t "$SLURM_CPUS_PER_TASK" \
        "$NUCLEAR_FA" \
        "${HIC_R1S[$i]}" "${HIC_R2S[$i]}" \
        2>> "${LOG_DIR}/bwa_hic_${SAMPLE}_rep${i}.log" \
    | samtools view \
        -F 0x904 -b \
        -@ "$(( SLURM_CPUS_PER_TASK / 2 ))" \
    | samtools sort \
        -@ "$(( SLURM_CPUS_PER_TASK / 2 ))" \
        -T "${HIC_DIR}/tmp_sort_rep${i}" \
        -o "$REP_BAM"

    samtools index "$REP_BAM"
    echo "  Rep $i: done $(date)"
    samtools flagstat "$REP_BAM" | head -3 | awk '{printf "    %s\n", $0}'
done

if [[ -f "$HIC_BAM" && -s "$HIC_BAM" ]]; then
    echo "  Merged BAM already exists, skipping."
elif [[ "${#REP_BAMS[@]}" -eq 1 ]]; then
    cp "${REP_BAMS[0]}" "$HIC_BAM"
    samtools index "$HIC_BAM"
    echo "  Single replicate — copied as merged BAM."
else
    echo "  Merging ${#REP_BAMS[@]} BAMs: $(date)"
    samtools merge -f -@ "$SLURM_CPUS_PER_TASK" "$HIC_BAM" "${REP_BAMS[@]}"
    samtools index "$HIC_BAM"
    echo "  Merge done: $(date)"
fi

echo "  Merged BAM stats:"
samtools flagstat "$HIC_BAM" | head -4 | awk '{printf "    %s\n", $0}'

# =============================================================================
# STEP 3: YAHS SCAFFOLDING
#
# Contig error correction is ON (default) — correct for raw hifiasm contigs
# with no N-gaps. YaHS reads the FAI from ${NUCLEAR_FA}.fai automatically.
# =============================================================================
echo ""
echo "--- Step 3: YaHS scaffolding ---"

echo "  Start: $(date)"
yahs \
    -e "$HICENZ" \
    "$NUCLEAR_FA" \
    "$HIC_BAM" \
    -o "$YAHS_PREFIX" \
    2>> "${LOG_DIR}/yahs_${SAMPLE}.log"
echo "  Done: $(date)"

[[ ! -s "$YAHS_FA" ]] && {
    echo "ERROR: YaHS produced no FASTA. Check: ${LOG_DIR}/yahs_${SAMPLE}.log"
    exit 1
}

N_SCAFFOLDS=$(grep -c '^>' "$YAHS_FA")

# =============================================================================
# REPORT
# =============================================================================
echo ""
echo "======================================================"
echo "YaHS SUMMARY: $SAMPLE"
echo "======================================================"
printf "  Input contigs   : %d\n" "$N_CTGS_BEFORE"
printf "  Mito removed    : %d\n" "$N_MITO"
printf "  Nuclear input   : %d\n" "$N_NUCLEAR"
printf "  YaHS scaffolds  : %d\n" "$N_SCAFFOLDS"
echo ""
echo "  Mito contigs    : $MITO_FA"
echo "  Nuclear contigs : $NUCLEAR_FA"
echo "  YaHS output     : $YAHS_FA"
echo ""
echo "  *** NEXT STEP ***"
echo "  Submit 03_cleanup_scaffold_hic_array.sh"
echo "======================================================"
echo "End time: $(date)"