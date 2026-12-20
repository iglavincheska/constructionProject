#!/usr/bin/env bash
#SBATCH --job-name=hic_matrix
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=8G
# Array: one task per sample x library (tasks/matrix.tsv).
# hicFindRestSite per enzyme (once per sample) -> hicBuildMatrix at BIN_SIZE
# for this library -> hicMergeMatrixBins. Libraries are summed in 04_sum.sh.
set -euo pipefail
HIC_SCRIPTS="${HIC_SCRIPTS:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis/1_hic/1_scripts}"
source "${HIC_SCRIPTS}/00_config.sh"
load_env

IFS=$'\t' read -r SAMPLE LIB <<< "$(pick_task matrix "${SLURM_ARRAY_TASK_ID:?}")"
T="${SLURM_CPUS_PER_TASK:-8}"
REF=$(ref_of "$SAMPLE")
B1=$(lib_bam "$SAMPLE" "$LIB" 1); B2=$(lib_bam "$SAMPLE" "$LIB" 2)
need "$REF" "$B1" "$B2"
KB=$((BIN_SIZE / 1000))
H5=$(lib_h5 "$SAMPLE" "$LIB" "$KB")
D=$(dirname "$H5"); mkdir -p "$D"
hicBuildMatrix --version

# ---- restriction sites (shared by all libraries of a sample -> lock) --------
IFS=',' read -r -a ENZ <<< "$(sample_field "$SAMPLE" enzymes)"
RS_FILES=(); RS_SEQS=(); DANGLING=()
for e in "${ENZ[@]}"; do
    dg=$(dangling_for "$e")
    pat="${e//N/.}"                                 # hicFindRestSite takes a regex
    bed="$(dirname "$REF")/$(basename "$REF" .fa)_${e}.bed"
    (
        flock -x 201
        if [[ ! -s "$bed" ]]; then
            hicFindRestSite --fasta "$REF" --searchPattern "$pat" -o "$bed.tmp" && mv "$bed.tmp" "$bed"
        fi
    ) 201>"$bed.lock"
    need "$bed"
    RS_FILES+=("$bed"); RS_SEQS+=("$pat"); DANGLING+=("${dg//N/.}")
    echo "  $e: $(wc -l < "$bed") sites, dangling $dg"
done

# ---- matrix for this library ------------------------------------------------
if [[ ! -s "$H5" ]]; then
    echo "[$(date)] ${SAMPLE} lib${LIB}: hicBuildMatrix ${BIN_SIZE} bp, MAPQ >= ${MIN_MAPQ}"
    hicBuildMatrix \
        --samFiles "$B1" "$B2" \
        --binSize "$BIN_SIZE" \
        --restrictionSequence "${RS_SEQS[@]}" \
        --danglingSequence "${DANGLING[@]}" \
        --restrictionCutFile "${RS_FILES[@]}" \
        --minMappingQuality "$MIN_MAPQ" \
        --threads "$T" \
        --QCfolder "$D/QC" \
        --outFileName "$H5.tmp.h5" \
        > "$D/hicBuildMatrix.log" 2>&1
    mv "$H5.tmp.h5" "$H5"
fi

for nb in $MERGE_BINS; do
    out=$(lib_h5 "$SAMPLE" "$LIB" $(( KB * nb )))
    [[ -s "$out" ]] && continue
    hicMergeMatrixBins -m "$H5" -nb "$nb" -o "$out.tmp.h5" && mv "$out.tmp.h5" "$out"
done

ls -lh "$D"/*.h5
echo "QC: $D/QC/hicQC.html"
echo "[$(date)] done"