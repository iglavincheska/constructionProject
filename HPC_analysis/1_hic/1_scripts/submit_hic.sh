#!/usr/bin/env bash
# submit_hic.sh  --  builds the task lists and submits
#   trim (sample x lib) -> map (sample x lib x mate) -> matrix (sample x lib)
#   -> sum (sample) -> plot (sample x resolution)
# as chained SLURM arrays (each step waits for ALL tasks of the previous one).
#
# Usage:
#   bash submit_hic.sh            # full pipeline
#   bash submit_hic.sh map        # start at mapping (trimmed reads exist)
#   bash submit_hic.sh matrix     # per-library matrices + sum
#   bash submit_hic.sh sum        # merges + sum + plots
#   bash submit_hic.sh plot       # plots only
# Steps whose outputs exist are skipped inside each task, so resubmitting is safe.
set -euo pipefail
export HIC_SCRIPTS="${HIC_SCRIPTS:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis/1_hic/1_scripts}"
source "${HIC_SCRIPTS}/00_config.sh"

STEPS=(trim map matrix sum plot)
SCRIPT_OF=([0]=01_trim.sh [1]=02_map.sh [2]=03_matrix.sh [3]=04_sum.sh [4]=05_plot.sh)

START="${1:-trim}"
start_i=-1
for i in "${!STEPS[@]}"; do [[ "${STEPS[$i]}" == "$START" ]] && start_i=$i; done
(( start_i >= 0 )) || die "start step must be one of: ${STEPS[*]}"

ensure_hic_env
make_tasklists
echo "Samples: $(sample_list | tr '\n' ' ')"
echo -n "Tasks  :"; for s in "${STEPS[@]}"; do echo -n " $s=$(wc -l < "$TASK_DIR/$s.tsv")"; done; echo

sub() {  # sub <step> <dependency or ""> <script>
    local dep=() n
    n=$(wc -l < "$TASK_DIR/$1.tsv")
    [[ -n "$2" ]] && dep=(--dependency=afterok:"$2")
    sbatch --parsable --export=ALL,HIC_SCRIPTS="$HIC_SCRIPTS" ${dep[@]+"${dep[@]}"} \
        --array=1-"$n" \
        --output="$LOG_DIR/%x_%A_%a.out" --error="$LOG_DIR/%x_%A_%a.err" \
        "$HIC_SCRIPTS/$3"
}

jid=""
for (( i=start_i; i<${#STEPS[@]}; i++ )); do
    jid=$(sub "${STEPS[$i]}" "$jid" "${SCRIPT_OF[$i]}")
    printf '%-7s: %s\n' "${STEPS[$i]}" "$jid"
done
echo "Logs: $LOG_DIR"