#!/bin/bash
# =============================================================================
# 01 - stream FASTQ members out of each sample's PacBio *_clean.tar(s) and
#      concatenate them into one gzipped FASTQ (no full extraction).
# Output: $READS_DIR/<s>.ccs.merged.fastq.gz, <s>.merge_report.tsv
# =============================================================================
#SBATCH --job-name=01_merge
#SBATCH --array=1-9                 # overridden by run_all.sh
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=01:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/2_results/logs/01_merge_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts/00_config.sh

i=$SLURM_ARRAY_TASK_ID
S=$(sample_field "$i" 1); TARS=$(sample_field "$i" 4)
[[ -n "$S" ]] || { echo "ERROR: no sample at row $i"; exit 1; }
OUT="$READS_DIR/$S.ccs.merged.fastq.gz"; TMP="$OUT.tmp"; REPORT="$READS_DIR/$S.merge_report.tsv"
echo "[$(date)] $S <- $TARS"

if [[ -s "$OUT" ]]; then echo "[SKIP] $OUT exists"; exit 0; fi
rm -f "$TMP"
n_arch=0; n_fastq=0
IFS=',' read -r -a tars <<< "$TARS"
for t in "${tars[@]}"; do
    a="$PACBIO_DIR/$t"
    [[ -f "$a" ]] || { echo "ERROR: archive not found: $a"; exit 1; }
    ((n_arch+=1))
    mapfile -t members < <(tar -tf "$a" | awk '/\.(fastq|fq)(\.gz)?$/ && $0 !~ /(^|\/)\._/')
    [[ ${#members[@]} -gt 0 ]] || { echo "ERROR: no FASTQ in $a"; tar -tf "$a"; exit 1; }
    for m in "${members[@]}"; do
        ((n_fastq+=1)); echo "  + $t :: $m"
        if [[ "$m" == *.gz ]]; then tar -xOf "$a" "$m" >> "$TMP"      # gzip members concatenate validly
        else tar -xOf "$a" "$m" | gzip -c >> "$TMP"; fi
    done
done
mv "$TMP" "$OUT"
printf "sample\tstatus\tn_archives\tn_fastq_entries\toutput\n%s\tOK\t%d\t%d\t%s\n" "$S" "$n_arch" "$n_fastq" "$OUT" > "$REPORT"
if (( n_fastq > n_arch )); then
    echo "NOTE: >1 FASTQ per archive - check the member list above (e.g. fail/unassigned reads)."
fi
echo "[$(date)] done: $OUT"
