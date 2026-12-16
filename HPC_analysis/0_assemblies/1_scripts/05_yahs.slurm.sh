#!/bin/bash
# =============================================================================
# 05 - Hi-C scaffolding with YaHS on raw hifiasm contigs (samples with Hi-C in
#      samples.tsv). Steps:
#   0  mito removal (minimap2 asm5 vs IPO323 mito; >=90% identity, contig covers
#      >=3% of the mito ref and >=50% of the contig is in that alignment)
#   1  bwa index + faidx of nuclear contigs
#   2  map each Hi-C library (bwa mem -5SP -T0), drop unmapped/secondary/supplementary,
#      NAME-sort, merge libraries
#   3  YaHS (contig error correction on; -e only if hic_enzyme != "-")
# Output: $YAHS_DIR/<s>/yahs_scaffolds_final.fa
# =============================================================================
#SBATCH --job-name=05_yahs
#SBATCH --array=1-9                 # overridden by run_all.sh (hic_indices)
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=6G
#SBATCH --time=12:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/2_results/logs/05_yahs_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts/00_config.sh

i=$SLURM_ARRAY_TASK_ID
S=$(sample_field "$i" 1); R1S=$(sample_field "$i" 6); R2S=$(sample_field "$i" 7); ENZ=$(sample_field "$i" 8)
[[ "$R1S" != "-" && -n "$R1S" ]] || { echo "ERROR: $S has no Hi-C in samples.tsv"; exit 1; }
IFS=',' read -r -a r1 <<< "$R1S"; IFS=',' read -r -a r2 <<< "$R2S"
[[ ${#r1[@]} -eq ${#r2[@]} ]] || { echo "ERROR: $S: ${#r1[@]} R1 vs ${#r2[@]} R2 files"; exit 1; }

P_CTG="$HIFIASM_DIR/$S/$S.p_ctg.fa"
D="$YAHS_DIR/$S"; mkdir -p "$D"
NUC="$D/nuclear.fa"; MITO_FA="$D/mito.fa"; MITO_LIST="$D/mito_contigs.txt"
BAM="$D/hic_merged.namesorted.bam"; YAHS_FA="$D/yahs_scaffolds_final.fa"
T=$SLURM_CPUS_PER_TASK

echo "[$(date)] $S  contigs=$P_CTG  Hi-C libraries=${#r1[@]}  enzyme=$ENZ"
[[ -s "$P_CTG" ]] || { echo "ERROR: hifiasm contigs missing: $P_CTG"; exit 1; }
for k in "${!r1[@]}"; do
    r1[$k]=$(abs_hic "${r1[$k]}"); r2[$k]=$(abs_hic "${r2[$k]}")
    [[ -f "${r1[$k]}" && -f "${r2[$k]}" ]] || { echo "ERROR: missing Hi-C pair: ${r1[$k]} / ${r2[$k]}"; exit 1; }
    r1[$k]=$(stage_to_scratch "${r1[$k]}") || { echo "ERROR: staging failed for ${r1[$k]}"; exit 1; }
    r2[$k]=$(stage_to_scratch "${r2[$k]}") || { echo "ERROR: staging failed for ${r2[$k]}"; exit 1; }
    echo "  lib $k: $(basename "${r1[$k]}") + $(basename "${r2[$k]}")"
done
if [[ -s "$YAHS_FA" ]]; then echo "[SKIP] $YAHS_FA exists"; exit 0; fi

gdc_modules minimap2 bwa samtools seqkit "$YAHS_MODULE"
N_IN=$(grep -c '^>' "$P_CTG")

# ---- step 0: mito removal ---------------------------------------------------
if [[ ! -s "$NUC" ]]; then
    if [[ -s "$MITO_REF" ]]; then
        minimap2 -x asm5 -t "$T" "$MITO_REF" "$P_CTG" 2> "$D/mito_minimap2.log" | awk '
            $11 > 0 && $10/$11 >= 0.90 {
                q = ($4-$3)/$2; r = ($9-$8)/$7
                if (r > br[$1]) { br[$1] = r; bq[$1] = q }
            }
            END { for (c in br) if (br[c] >= 0.03 && bq[c] >= 0.50) print c }' | sort -u > "$MITO_LIST"
    else
        echo "WARNING: mito reference not found ($MITO_REF) - no mito removal"; : > "$MITO_LIST"
    fi
    if [[ -s "$MITO_LIST" ]]; then
        seqkit grep    -f "$MITO_LIST" "$P_CTG" > "$MITO_FA"
        seqkit grep -v -f "$MITO_LIST" "$P_CTG" > "$NUC.tmp"
    else
        : > "$MITO_FA"; cp "$P_CTG" "$NUC.tmp"
    fi
    mv "$NUC.tmp" "$NUC"
fi
N_MITO=$(wc -l < "$MITO_LIST"); N_NUC=$(grep -c '^>' "$NUC")
echo "  contigs in=$N_IN  mito removed=$N_MITO  nuclear=$N_NUC"

# ---- step 1: index ------------------------------------------------------------
[[ -f "$NUC.bwt" ]] || bwa index "$NUC" 2> "$D/bwa_index.log"
[[ -f "$NUC.fai" ]] || samtools faidx "$NUC"

# ---- step 2: map each library, name-sort, merge ------------------------------
# Name-sorted BAM: YaHS then pairs mates directly, uses alignment mid-points and
# applies its MAPQ filter (-q). With a coordinate-sorted BAM, -q is ignored.
LIB_BAMS=()
for k in "${!r1[@]}"; do
    LB="$D/hic_lib$k.namesorted.bam"; LIB_BAMS+=("$LB")
    if [[ -s "$LB" ]]; then echo "  lib $k: exists, skip"; continue; fi
    echo "  [$(date)] lib $k: ${r1[$k]}"
    bwa mem -5SP -T0 -t "$T" "$NUC" "${r1[$k]}" "${r2[$k]}" 2> "$D/bwa_lib$k.log" \
      | samtools view -u -F 0x904 - \
      | samtools sort -n -@ "$T" -m 1500M -T "$D/tmp_sort_lib$k" -o "$LB.tmp.bam" -
    mv "$LB.tmp.bam" "$LB"
    samtools flagstat -@ "$T" "$LB" | head -1
done
if [[ ! -s "$BAM" ]]; then
    if [[ ${#LIB_BAMS[@]} -eq 1 ]]; then ln -sf "$(basename "${LIB_BAMS[0]}")" "$BAM"
    else samtools merge -n -f -@ "$T" -o "$BAM.tmp.bam" "${LIB_BAMS[@]}" && mv "$BAM.tmp.bam" "$BAM"; fi
fi

# ---- step 3: YaHS -------------------------------------------------------------
ENZ_OPT=(); [[ "$ENZ" != "-" && -n "$ENZ" ]] && ENZ_OPT=(-e "$ENZ")
# shellcheck disable=SC2086
yahs "${ENZ_OPT[@]}" $YAHS_OPTS -o "$D/yahs" "$NUC" "$BAM" 2> "$D/yahs.log"
[[ -s "$YAHS_FA" ]] || { echo "ERROR: YaHS produced no FASTA, see $D/yahs.log"; exit 1; }

echo "======================================================"
printf "YaHS %s: contigs in=%d  mito=%d  nuclear=%d  scaffolds=%d\n" \
    "$S" "$N_IN" "$N_MITO" "$N_NUC" "$(grep -c '^>' "$YAHS_FA")"
echo "  $YAHS_FA"
echo "[$(date)] done"
