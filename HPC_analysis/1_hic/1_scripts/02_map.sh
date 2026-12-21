#!/usr/bin/env bash
#SBATCH --job-name=hic_map
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=12
#SBATCH --mem-per-cpu=2G
# Array: one task per sample x library x mate (tasks/map.tsv).
# Maps one trimmed mate of one library as single-end with bwa mem. Output BAM
# is unsorted on purpose: hicBuildMatrix walks the R1 and R2 BAMs in parallel
# by read order.
set -euo pipefail
HIC_SCRIPTS="${HIC_SCRIPTS:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis/1_hic/1_scripts}"
source "${HIC_SCRIPTS}/00_config.sh"
load_env

IFS=$'\t' read -r SAMPLE LIB MATE <<< "$(pick_task map "${SLURM_ARRAY_TASK_ID:?}")"
T="${SLURM_CPUS_PER_TASK:-16}"
D="${MAP_DIR}/${SAMPLE}"; mkdir -p "$D"
FQ=$(trim_fq "$SAMPLE" "$LIB" "$MATE")
BAM=$(lib_bam "$SAMPLE" "$LIB" "$MATE")
TAG="${SAMPLE}_lib${LIB}_R${MATE}"

if [[ -s "$BAM" ]]; then echo "skip: $BAM exists"; exit 0; fi
need "$FQ"

# ---- reference: symlink + index once per sample (all its map tasks share it) -
REF=$(ref_of "$SAMPLE"); mkdir -p "$(dirname "$REF")"
(
    flock -x 200
    [[ -e "$REF" ]] || ln -s "$(assembly_of "$SAMPLE")" "$REF"
    if [[ ! -s "$REF.bwt" ]]; then
        echo "[$(date)] bwa index $REF"
        bwa index "$REF"
    fi
    [[ -s "$REF.fai" ]] || samtools faidx "$REF"
) 200>"$REF.lock"

# ---- map --------------------------------------------------------------------
echo "[$(date)] $TAG -> $(basename "$REF")"
echo "  input: $FQ"
bwa 2>&1 | grep Version || true
bwa mem -t "$T" $BWA_HIC_OPTS "$REF" "$FQ" 2> "$D/bwa_lib${LIB}_R${MATE}.log" \
    | samtools view -@ "$T" -b -o "$BAM.tmp" -
mv "$BAM.tmp" "$BAM"

samtools flagstat -@ "$T" "$BAM" > "$D/${TAG}.flagstat.txt"
head -5 "$D/${TAG}.flagstat.txt"
echo "[$(date)] done"