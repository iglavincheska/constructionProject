#!/bin/bash
# =============================================================================
# 02 - validate each merged FASTQ: gzip integrity, 4-line structure, and read
#      count == sum of reads in the source tar members. Fails the task (and so
#      blocks all downstream afterok jobs) on any error.
# Output: $READS_DIR/<s>.validation.tsv
# =============================================================================
#SBATCH --job-name=02_validate
#SBATCH --array=1-9                 # overridden by run_all.sh
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:30:00
#SBATCH --output=/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/2_results/logs/02_validate_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts/00_config.sh

i=$SLURM_ARRAY_TASK_ID
S=$(sample_field "$i" 1); TARS=$(sample_field "$i" 4)
F="$READS_DIR/$S.ccs.merged.fastq.gz"; V="$READS_DIR/$S.validation.tsv"
[[ -s "$F" ]] || { echo "ERROR: merged FASTQ missing: $F"; exit 1; }

status=OK; notes=()
# 1) gzip integrity
if ! gzip -t "$F" 2>/dev/null; then status=FAIL; notes+=("broken_gzip"); fi
# 2) structure + read count in one pass (header lines must start with @, separators with +)
read -r nr bad < <(gzip -cd "$F" | awk 'NR%4==1 && !/^@/{b++} NR%4==3 && !/^\+/{b++} END{print NR, b+0}')
(( nr % 4 == 0 )) || { status=FAIL; notes+=("NR%4=$((nr%4))"); }
(( bad == 0 ))    || { status=FAIL; notes+=("bad_record_lines=$bad"); }
dst=$(( nr / 4 ))
# 3) source read count from the tar members
src=0
IFS=',' read -r -a tars <<< "$TARS"
for t in "${tars[@]}"; do
    a="$PACBIO_DIR/$t"
    while IFS= read -r m; do
        if [[ "$m" == *.gz ]]; then n=$(tar -xOf "$a" "$m" | gzip -cd | awk 'END{print int(NR/4)}')
        else n=$(tar -xOf "$a" "$m" | awk 'END{print int(NR/4)}'); fi
        src=$(( src + n ))
    done < <(tar -tf "$a" | awk '/\.(fastq|fq)(\.gz)?$/ && $0 !~ /(^|\/)\._/')
done
(( src == dst )) || { status=FAIL; notes+=("read_mismatch src=$src merged=$dst"); }

printf "sample\tstatus\treads_source\treads_merged\tnotes\n%s\t%s\t%d\t%d\t%s\n" \
    "$S" "$status" "$src" "$dst" "${notes[*]:--}" | tee "$V"
[[ $status == OK ]] || exit 1
