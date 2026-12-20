#!/usr/bin/env bash
#SBATCH --job-name=hic_trim
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2G
# Array: one task per sample x library (tasks/trim.tsv).
# gzip -t on both raw mates, Trimmomatic PE, keep paired reads only.
set -euo pipefail
HIC_SCRIPTS="${HIC_SCRIPTS:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis/1_hic/1_scripts}"
source "${HIC_SCRIPTS}/00_config.sh"
load_env

IFS=$'\t' read -r SAMPLE LIB <<< "$(pick_task trim "${SLURM_ARRAY_TASK_ID:?}")"
T="${SLURM_CPUS_PER_TASK:-8}"
D="${TRIM_DIR}/${SAMPLE}"; mkdir -p "$D"
P1="$D/lib${LIB}_R1P.fq.gz"; P2="$D/lib${LIB}_R2P.fq.gz"; LOG="$D/lib${LIB}.trimmomatic.log"

if [[ -s "$P1" && -s "$P2" ]]; then echo "skip: $SAMPLE lib $LIB already trimmed"; exit 0; fi

R1=$(lib_fastq "$SAMPLE" 1 "$LIB"); R2=$(lib_fastq "$SAMPLE" 2 "$LIB")
echo "[$(date)] $SAMPLE lib $LIB"; echo "  R1: $R1"; echo "  R2: $R2"

for f in "$R1" "$R2"; do
    [[ "$f" == *.gz ]] || continue
    gzip -t "$f" 2>/dev/null || die "truncated/corrupt gzip: $f"
done

if [[ -z "$TRIM_ADAPTERS" ]]; then
    TRIM_ADAPTERS=$(find "$(dirname "$(readlink -f "$(command -v trimmomatic)")")/.." \
        -name 'TruSeq3-PE-2.fa' 2>/dev/null | head -1 || true)
fi
need "$TRIM_ADAPTERS"
trimmomatic -version

trimmomatic PE -threads "$T" -phred33 "$R1" "$R2" \
    "$P1.tmp.gz" "$D/lib${LIB}_R1U.fq.gz" "$P2.tmp.gz" "$D/lib${LIB}_R2U.fq.gz" \
    ILLUMINACLIP:"$TRIM_ADAPTERS":2:30:10 $TRIM_STEPS 2> "$LOG"

# Trimmomatic can print "Completed successfully" after a read error in a worker thread
grep -q 'Exception' "$LOG" && die "Trimmomatic exception, see $LOG"
grep -q 'Completed successfully' "$LOG" || die "Trimmomatic did not complete, see $LOG"

mv "$P1.tmp.gz" "$P1"; mv "$P2.tmp.gz" "$P2"
rm -f "$D/lib${LIB}_R1U.fq.gz" "$D/lib${LIB}_R2U.fq.gz"
grep 'Input Read Pairs' "$LOG"
echo "[$(date)] done"
