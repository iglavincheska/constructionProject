#!/bin/bash
# =============================================================================
# 04 - hifiasm de novo assembly, one task per sample.
# Input: decontaminated FASTQ for decontam=yes samples, merged FASTQ otherwise.
# Output: $HIFIASM_DIR/<s>/<s>.p_ctg.fa
# =============================================================================
#SBATCH --job-name=04_hifiasm
#SBATCH --array=1-9                 # overridden by run_all.sh
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=4G
#SBATCH --time=06:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/2_results/logs/04_hifiasm_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts/00_config.sh

i=$SLURM_ARRAY_TASK_ID
S=$(sample_field "$i" 1); DC=$(sample_field "$i" 5)
READS=$(reads_for "$S" "$DC")
D="$HIFIASM_DIR/$S"; FA="$D/$S.p_ctg.fa"; mkdir -p "$D"
echo "[$(date)] $S  reads=$READS  opts='$HIFIASM_OPTS'"
[[ -s "$READS" ]] || { echo "ERROR: reads not found: $READS (decontam=$DC)"; exit 1; }

if [[ -s "$FA" ]]; then echo "[SKIP] $FA exists"; exit 0; fi
gdc_modules "$HIFIASM_MODULE"
# shellcheck disable=SC2086
hifiasm -o "$D/$S" -t "$SLURM_CPUS_PER_TASK" $HIFIASM_OPTS "$READS" 2> "$D/$S.hifiasm.log"
awk '/^S/{print ">"$2; print $3}' "$D/$S.bp.p_ctg.gfa" > "$FA.tmp"
[[ -s "$FA.tmp" ]] || { echo "ERROR: empty primary contigs for $S"; exit 1; }
mv "$FA.tmp" "$FA"
awk '/^>/{n++; next}{L+=length($0)} END{printf "contigs=%d total_bp=%d\n", n, L}' "$FA"
echo "[$(date)] done: $FA"
