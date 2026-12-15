#!/usr/bin/env bash
# =============================================================================
# depth_check_array.sh
# SLURM array job: map HiFi reads back to RagTag scaffolded assembly,
# report per-chromosome mean depth via samtools coverage.
#
# Submit: sbatch depth_check_array.sh
# =============================================================================

#SBATCH --job-name=depth_check
#SBATCH --array=0-3
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=4G
#SBATCH --time=02:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/3_PacBio/logs/depth_%A_%a.out
#SBATCH --error=/cluster/scratch/iglavinchesk/3_PacBio/logs/depth_%A_%a.err

set -euo pipefail

# =============================================================================
# PATHS
# =============================================================================
READS_DIR="/cluster/scratch/iglavinchesk/3_PacBio/0_data/postevol_Pacbio/merged_fastq"
ASM_DIR="/cluster/scratch/iglavinchesk/3_PacBio/2_scaffolded_clean_tests"
OUT_DIR="/cluster/scratch/iglavinchesk/3_PacBio/3_depth_test"
LOG_DIR="/cluster/scratch/iglavinchesk/3_PacBio/logs"
mkdir -p "$OUT_DIR" "$LOG_DIR"

# =============================================================================
# MODULES
# =============================================================================
source /cluster/project/gdc/shared/stack/GDCstack.sh
module load minimap2
module load samtools

# =============================================================================
# SAMPLES
# =============================================================================
SAMPLES=(
    "IPO323_WT_parent"           # 0
)

# =============================================================================
# GET THIS JOB'S SAMPLE
# =============================================================================
SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"
READS="${READS_DIR}/${SAMPLE}.ccs.merged.fastq.gz"
ASM="${ASM_DIR}/${SAMPLE}/2_ragtag/ragtag.scaffold.fasta"
SAMPLE_OUT="${OUT_DIR}/${SAMPLE}"
mkdir -p "$SAMPLE_OUT"

BAM="${SAMPLE_OUT}/hifi_vs_asm.bam"
DEPTH_TSV="${SAMPLE_OUT}/depth_per_chrom.tsv"
DEPTH_REPORT="${SAMPLE_OUT}/depth_report.txt"

echo "======================================================"
echo "Sample    : $SAMPLE"
echo "Reads     : $READS"
echo "Assembly  : $ASM"
echo "Start     : $(date)"
echo "======================================================"

[[ ! -f "$READS" ]] && { echo "ERROR: reads not found: $READS"; exit 1; }
[[ ! -f "$ASM"   ]] && { echo "ERROR: assembly not found: $ASM"; exit 1; }

# =============================================================================
# STEP 1: MAP + SORT
# =============================================================================
if [[ -f "$BAM" && -s "$BAM" ]]; then
    echo "BAM already exists, skipping mapping."
else
    echo "--- Mapping HiFi reads ---"
    minimap2 \
        -ax map-hifi \
        -t "$SLURM_CPUS_PER_TASK" \
        "$ASM" "$READS" \
        2>> "${LOG_DIR}/minimap2_depth_${SAMPLE}.log" \
    | samtools sort \
        -@ "$SLURM_CPUS_PER_TASK" \
        -T "${SAMPLE_OUT}/tmp_sort" \
        -o "$BAM"
    samtools index "$BAM"
    echo "Mapping done: $(date)"
fi

# =============================================================================
# STEP 2: PER-CHROMOSOME DEPTH
# =============================================================================
echo ""
echo "--- samtools coverage ---"

samtools coverage "$BAM" > "$DEPTH_TSV"

# =============================================================================
# REPORT: depth per chromosome, sorted numerically, with deviation from median
# =============================================================================
awk '
NR == 1 { next }                          # skip header

# skip unplaced contigs and mito for the median calculation
$1 ~ /_RagTag$/ && $1 !~ /unplaced/ {
    chr = $1
    sub(/_RagTag$/, "", chr)              # strip suffix for display
    sub(/^.*_/, "", chr)                  # keep just the number or label
    gsub(/[^0-9a-zA-Z]/, "", chr)
    depth[chr] = $7                       # meandepth (col 7)
    cov[chr]   = $6                       # coverage% (col 6)
    reads[chr] = $4                       # numreads  (col 4)
    names[chr] = $1
    n++
    vals[n] = $7
}

END {
    # median of depth values
    asort(vals)
    med = (n % 2) ? vals[int(n/2)+1] : (vals[n/2] + vals[n/2+1]) / 2

    printf "%-25s  %8s  %8s  %10s  %8s  %s\n",
        "chromosome", "depth", "cov_%", "numreads", "rel_med", "flag"
    printf "%-25s  %8s  %8s  %10s  %8s  %s\n",
        "-------------------------", "--------", "--------", "----------", "--------", "----"

    # collect keys and sort numerically
    k = 0
    for (c in depth) keys[++k] = c
    for (i = 1; i <= k; i++)
        for (j = i+1; j <= k; j++)
            if (keys[i]+0 > keys[j]+0) { t=keys[i]; keys[i]=keys[j]; keys[j]=t }

    for (i = 1; i <= k; i++) {
        c = keys[i]
        rel = (med > 0) ? depth[c] / med : 0
        flag = ""
        if      (rel > 1.75) flag = "!!! possible collapse (2x)"
        else if (rel > 1.30) flag = "!  elevated"
        else if (rel < 0.50) flag = "!!! near-zero — missing?"
        else if (rel < 0.70) flag = "!  low"
        printf "%-25s  %8.1f  %8.2f  %10d  %8.2f  %s\n",
            names[c], depth[c], cov[c], reads[c], rel, flag
    }
    printf "\n  Median depth across chromosomes: %.1f×\n", med
}
' "$DEPTH_TSV" | tee "$DEPTH_REPORT"

echo ""
echo "======================================================"
echo "Done   : $SAMPLE"
echo "TSV    : $DEPTH_TSV"
echo "Report : $DEPTH_REPORT"
echo "End    : $(date)"
echo "======================================================"