#!/bin/bash
# =============================================================================
# 06 - Self-mapping QC: flag regions with normal depth but zero spanning reads
#
#   1  map each sample's CCS/HiFi reads back onto its own filtered assembly
#   2  run flag_spanning_drops.py to find bins covered by reads that all start
#      or end inside them — the signature of a misjoin or collapsed repeat
#
# Driven by a TSV (sample, assembly, reads) so the pairing is explicit and
# reviewable rather than guessed from file names.
#
# Usage:
#   bash 06_spanning_drops.sh --make-table     # write samples_spanning.tsv, then CHECK IT
#   sbatch --array=1-$(grep -vc '^#' .../samples_spanning.tsv) 06_spanning_drops.sh
# =============================================================================
#SBATCH --job-name=06_spandrop
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:10:00
#SBATCH --output=/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/2_results/logs/06_spandrop_%A_%a.log

set -euo pipefail

source /cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts/00_config.sh

BASE="/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies"
ASM_DIR="$BASE/2_results/filtered"
READ_DIR="$BASE/2_results/01_reads"
BAM_DIR="$BASE/2_results/misassembly_check/02_selfmap"
OUT_DIR="$BASE/2_results/misassembly_check/03_spanning"
SCRIPTS="$BASE/1_scripts"
TABLE="$SCRIPTS/samples_spanning.tsv"
PY="$SCRIPTS/helpers/flag_spanning_drops.py"

BIN_SIZE=1000
MIN_DEPTH_FRACTION=0.25
MAPQ=1

# ---------------------------------------------------------------- make table --
# Pairs each filtered assembly with the read set whose sample name it contains.
# Any assembly whose sample cannot be resolved is written with reads=UNRESOLVED
# so the run fails loudly instead of mapping the wrong reads.
if [[ "${1:-}" == "--make-table" ]]; then
    mkdir -p "$(dirname "$TABLE")"
    printf '# sample\tassembly\treads\n' > "$TABLE"
    for fa in "$ASM_DIR"/*.filtered.fa; do
        base=$(basename "$fa" .filtered.fa)
        sample=${base%_yahs_scaffolds_final}
        reads="$READ_DIR/${sample}.ccs.merged.fastq.gz"
        [[ -s "$reads" ]] || reads="UNRESOLVED"
        printf '%s\t%s\t%s\n' "$sample" "$fa" "$reads" >> "$TABLE"
    done
    column -t -s$'\t' "$TABLE"
    echo
    echo "Check the table above before submitting; fix any UNRESOLVED rows by hand."
    exit 0
fi

# ------------------------------------------------------------------ array task --
[[ -n "${SLURM_ARRAY_TASK_ID:-}" ]] || { echo "run with sbatch --array=..." >&2; exit 1; }
[[ -s "$TABLE" ]] || { echo "missing $TABLE (run --make-table first)" >&2; exit 1; }

row=$(grep -v '^#' "$TABLE" | sed -n "${SLURM_ARRAY_TASK_ID}p")
[[ -n "$row" ]] || { echo "no row ${SLURM_ARRAY_TASK_ID} in $TABLE" >&2; exit 1; }
SAMPLE=$(cut -f1 <<< "$row")
ASM=$(cut -f2 <<< "$row")
READS=$(cut -f3 <<< "$row")

[[ "$READS" != "UNRESOLVED" ]] || { echo "ERROR: $SAMPLE has no read file assigned" >&2; exit 1; }
[[ -s "$ASM"   ]] || { echo "ERROR: missing assembly $ASM" >&2; exit 1; }
[[ -s "$READS" ]] || { echo "ERROR: missing reads $READS" >&2; exit 1; }

mkdir -p "$BAM_DIR" "$OUT_DIR" "$(dirname "${BASE}/2_results/logs/x")"
T=${SLURM_CPUS_PER_TASK:-8}
BAM="$BAM_DIR/${SAMPLE}.self.bam"

echo "[$(date)] $SAMPLE"
echo "  assembly: $ASM"
echo "  reads   : $READS"

# ---- modules --------------------------------------------------------------
# Match whatever your other scripts load; these names vary by stack version.
module load stack
source "${GDC_STACK}"
module load ${ALN_MODULES:-minimap2 samtools}

# pysam + numpy: use the conda env that has them
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${SPAN_ENV:-WP3}"

minimap2 --version
samtools --version | head -1
$PY_BIN -c "import pysam, numpy; print('pysam', pysam.__version__, '| numpy', numpy.__version__)"

# ---- step 1: self-mapping --------------------------------------------------
# -x map-hifi, NOT map-pb: these are CCS/HiFi reads. map-pb is tuned for noisy
# CLR data and will misalign HiFi reads around repeats, which is exactly where
# this analysis looks.
if [[ -s "$BAM" && -s "$BAM.bai" ]]; then
    echo "  [SKIP] $BAM exists"
else
    echo "  [$(date)] mapping ..."
    minimap2 -ax map-hifi -t "$T" "$ASM" "$READS" 2> "$BAM_DIR/${SAMPLE}.minimap2.log" \
      | samtools sort -@ "$T" -m 2G -T "$BAM_DIR/tmp_${SAMPLE}" -o "$BAM.tmp.bam" -
    mv "$BAM.tmp.bam" "$BAM"
    samtools index -@ "$T" "$BAM"
fi
samtools flagstat -@ "$T" "$BAM" | head -5

# ---- step 2: spanning-drop scan -------------------------------------------
echo "  [$(date)] scanning for spanning drops ..."
$PY_BIN "$PY" \
    --bam "$BAM" \
    --bin-size "$BIN_SIZE" \
    --min-depth-fraction "$MIN_DEPTH_FRACTION" \
    --mapq "$MAPQ" \
    --out "$OUT_DIR/${SAMPLE}"

echo "[$(date)] done: $OUT_DIR/${SAMPLE}.flagged.bed"