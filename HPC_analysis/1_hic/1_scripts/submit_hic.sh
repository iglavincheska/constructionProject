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
#   bash submit_hic.sh trim --check   # preflight only, submit nothing
#   SKIP_CHECK=1 bash submit_hic.sh   # bypass the preflight
# Steps whose outputs exist are skipped inside each task, so resubmitting is safe.
set -euo pipefail
export HIC_SCRIPTS="${HIC_SCRIPTS:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis/1_hic/1_scripts}"
source "${HIC_SCRIPTS}/00_config.sh"

STEPS=(trim map matrix sum plot)
SCRIPT_OF=([0]=01_trim.sh [1]=02_map.sh [2]=03_matrix.sh [3]=04_sum.sh [4]=05_plot.sh)

START="${1:-trim}"
CHECK_ONLY=""
[[ "${2:-}" == "--check" || "${1:-}" == "--check" ]] && CHECK_ONLY=1
[[ "${1:-}" == "--check" ]] && START=trim

start_i=-1
for i in "${!STEPS[@]}"; do [[ "${STEPS[$i]}" == "$START" ]] && start_i=$i; done
(( start_i >= 0 )) || die "start step must be one of: ${STEPS[*]}"

ensure_hic_env
make_tasklists

# --------------------------------------------------------------- preflight
# A job that fails on a missing input has still waited in the queue first, and
# a chained array fails all the way down. Everything checkable from the login
# node is checked here instead.
preflight() {
    local step_i="$1"
    local step="${STEPS[$step_i]}"
    local -a problems=()
    local -a warnings=()

    # 1. every script in the chain we are about to submit
    local i
    for (( i=step_i; i<${#STEPS[@]}; i++ )); do
        local sc="$HIC_SCRIPTS/${SCRIPT_OF[$i]}"
        [[ -f "$sc" ]] || problems+=("script missing: $sc")
        [[ -r "$sc" ]] || problems+=("script unreadable: $sc")
    done

    # 2. task lists exist and are not empty
    for (( i=step_i; i<${#STEPS[@]}; i++ )); do
        local tl="$TASK_DIR/${STEPS[$i]}.tsv"
        if [[ ! -f "$tl" ]]; then
            problems+=("task list missing: $tl")
        elif [[ ! -s "$tl" ]]; then
            problems+=("task list empty: $tl (make_tasklists produced no ${STEPS[$i]} tasks)")
        fi
    done

    # 3. somewhere to write
    mkdir -p "$LOG_DIR" 2>/dev/null || problems+=("cannot create LOG_DIR: $LOG_DIR")
    [[ -w "$LOG_DIR" ]] || problems+=("LOG_DIR not writable: $LOG_DIR")

    # 4. inputs for the STARTING step. trim.tsv is <sample>\t<lib_index>
    #    and map.tsv is <sample>\t<lib_index>\t<mate>, so the paths live in
    #    the samples table and must be resolved the way the task scripts do:
    #    the (lib_index+1)-th comma-separated entry of hic_r1 / hic_r2.
    local TABLE="${HIC_SAMPLE_TABLE:-${SAMPLE_TABLE:-${SAMPLES:-${SAMPLES_TSV:-}}}}"
    if [[ -z "$TABLE" || ! -s "$TABLE" ]]; then
        warnings+=("samples table not found - set HIC_SAMPLE_TABLE to it; \
no input paths were verified")
    else
        echo "  samples table: $TABLE"
        # Columns are found by header name, not position: the table layouts in
        # use differ (hic_r1 is column 5 in one, 6 in another).
        local cols
        cols=$(awk -F'\t' '/^#/ && !done {
                   for (i = 1; i <= NF; i++) {
                       h = $i; sub(/^#[ \t]*/, "", h); gsub(/^[ \t]+|[ \t]+$/, "", h)
                       if (h == "hic_r1") r1 = i
                       if (h == "hic_r2") r2 = i
                   }
                   if (r1 && r2) { print r1" "r2; done = 1 }
               }' "$TABLE")
        if [[ -z "$cols" ]]; then
            problems+=("no hic_r1/hic_r2 header columns in $TABLE")
        else
            local c1 c2; read -r c1 c2 <<< "$cols"
            # assembly column, by header name, resolved against ASM_DIR
            local casm
            casm=$(awk -F'\t' '/^#/ && !d {
                       for (i = 1; i <= NF; i++) {
                           h = $i; sub(/^#[ \t]*/, "", h); gsub(/^[ \t]+|[ \t]+$/, "", h)
                           if (h == "assembly") { print i; d = 1 }
                       }
                   }' "$TABLE")
            local tl="$TASK_DIR/$step.tsv"
            local checked=0 missing=0 n_empty=0
            while IFS=$'\t' read -r samp lib _rest; do
                [[ -z "$samp" || "$samp" == \#* ]] && continue
                # With ONLY set, an unrelated sample's missing file must not
                # block a single-sample run.
                [[ -n "${ONLY:-}" && "$samp" != "${ONLY}" ]] && continue
                local row
                row=$(awk -F'\t' -v s="$samp" '!/^#/ && $1 == s {print; exit}' "$TABLE")
                if [[ -z "$row" ]]; then
                    problems+=("$samp is in $step.tsv but not in the samples table")
                    continue
                fi
                if [[ -n "$casm" ]]; then
                    local asm_f asm_p
                    asm_f=$(printf '%s\n' "$row" | cut -f"$casm")
                    asm_p="$asm_f"
                    [[ "$asm_p" != /* && -n "${ASM_DIR:-}" ]] && asm_p="$ASM_DIR/$asm_f"
                    if [[ ! -s "$asm_p" ]]; then
                        problems+=("$samp: assembly not found -> $asm_p")
                    fi
                    # A sample pointing at another sample's assembly runs to
                    # completion and produces matrices on the wrong coordinates.
                    case "$asm_f" in
                        "$samp"*)     n_own=$(( ${n_own:-0} + 1 )) ;;
                        *_parent.*)   n_parent=$(( ${n_parent:-0} + 1 )) ;;
                        *) warnings+=("$samp: assembly is named for a different \
sample -> $asm_f") ;;
                    esac
                fi
                local f1 f2 n1 n2
                f1=$(printf '%s\n' "$row" | cut -f"$c1")
                f2=$(printf '%s\n' "$row" | cut -f"$c2")
                n1=$(printf '%s' "$f1" | awk -F',' '{print NF}')
                n2=$(printf '%s' "$f2" | awk -F',' '{print NF}')
                if (( n1 != n2 )); then
                    problems+=("$samp: hic_r1 lists $n1 file(s), hic_r2 lists $n2")
                fi
                if (( lib + 1 > n1 )); then
                    problems+=("$samp: $step.tsv asks for library index $lib but \
hic_r1 lists only $n1 file(s) (indices 0-$(( n1 - 1 )))")
                    continue
                fi
                local m
                for m in 1 2; do
                    local f path
                    f=$([[ $m == 1 ]] && printf '%s' "$f1" || printf '%s' "$f2")
                    path=$(printf '%s' "$f" | cut -d',' -f"$(( lib + 1 ))")
                    [[ -z "$path" ]] && continue
                    # relative paths are resolved against RAW_DIR, as the tasks do
                    if [[ "$path" != /* ]]; then
                        if [[ -n "${RAW_DIR:-}" ]]; then
                            path="$RAW_DIR/$path"
                        else
                            warnings+=("$samp lib $lib mate $m is a relative path \
and RAW_DIR is unset: $path")
                            continue
                        fi
                    fi
                    checked=$(( checked + 1 ))
                    if [[ ! -e "$path" ]]; then
                        problems+=("missing: $samp lib $lib R$m -> $path")
                        missing=$(( missing + 1 ))
                    elif [[ ! -s "$path" ]]; then
                        problems+=("empty: $samp lib $lib R$m -> $path")
                        n_empty=$(( n_empty + 1 ))
                    fi
                done
            done < "$tl"
            # Every sample pointing at a *_parent assembly is a deliberate
            # parent-coordinate table, not nine mistakes.
            if (( ${n_parent:-0} > 0 )); then
                if (( ${n_own:-0} == 0 )); then
                    echo "  all ${n_parent} sample(s) map to a parent assembly \
- parent-coordinate run"
                else
                    warnings+=("${n_parent} sample(s) map to a parent assembly \
while ${n_own} map to their own - is that intended?")
                fi
            fi
            if (( checked == 0 )); then
                warnings+=("no paths resolved from $tl - nothing was verified")
            else
                echo "  checked $checked Hi-C file(s): \
$(( checked - missing - n_empty )) ok, $missing missing, $n_empty empty"
            fi
        fi
    fi

    # One sample can appear in many tasks, so the same problem is found
    # repeatedly; report each once, in the order first seen.
    if (( ${#warnings[@]} )); then
        printf 'WARNING: %s\n' "${warnings[@]}" | awk '!seen[$0]++' >&2
    fi
    if (( ${#problems[@]} )); then
        local uniq_n
        uniq_n=$(printf '%s\n' "${problems[@]}" | awk '!seen[$0]++' | wc -l)
        echo >&2
        printf 'PREFLIGHT FAILED (%d problem(s)):\n' "$uniq_n" >&2
        printf '%s\n' "${problems[@]}" | awk '!seen[$0]++ {print "  "$0}' >&2
        echo >&2
        echo "Nothing was submitted. Fix the above, or re-run with SKIP_CHECK=1" >&2
        echo "to queue anyway." >&2
        return 1
    fi
    echo "  preflight OK"
    return 0
}

echo "Samples: $(sample_list | tr '\n' ' ')"
echo -n "Tasks  :"; for s in "${STEPS[@]}"; do echo -n " $s=$(wc -l < "$TASK_DIR/$s.tsv")"; done; echo

if [[ -z "${SKIP_CHECK:-}" ]]; then
    echo "Preflight (starting at '$START'):"
    preflight "$start_i" || exit 1
else
    echo "Preflight skipped (SKIP_CHECK set)"
fi

if [[ -n "$CHECK_ONLY" ]]; then
    echo "--check given: nothing submitted."
    exit 0
fi

# With ONLY set, submit a SPARSE array over just that sample's line numbers.
# The index still maps to the same line of the same task list, so the step
# scripts need no change.
indices_for() {   # step -> array spec, or empty when there is nothing to run
    local tl="$TASK_DIR/$1.tsv"
    if [[ -z "${ONLY:-}" ]]; then
        local n; n=$(wc -l < "$tl")
        (( n > 0 )) && printf '1-%s' "$n"
        return
    fi
    awk -v s="$ONLY" '$1 == s {print NR}' "$tl" | paste -sd, -
}

sub() {  # sub <step> <dependency or ""> <script> ; echoes the job id, or nothing
    local dep=() spec
    spec=$(indices_for "$1")
    if [[ -z "$spec" ]]; then
        printf 'no tasks' >&2
        return 1
    fi
    [[ -n "$2" ]] && dep=(--dependency=afterok:"$2")
    sbatch --parsable --export=ALL,HIC_SCRIPTS="$HIC_SCRIPTS" ${dep[@]+"${dep[@]}"} \
        --array="$spec" \
        --output="$LOG_DIR/%x_%A_%a.out" --error="$LOG_DIR/%x_%A_%a.err" \
        "$HIC_SCRIPTS/$3"
}

jid=""
for (( i=start_i; i<${#STEPS[@]}; i++ )); do
    # A step with nothing to run gets no job; the next step then chains to the
    # last job actually submitted, not to one that does not exist.
    if new=$(sub "${STEPS[$i]}" "$jid" "${SCRIPT_OF[$i]}" 2>/dev/null); then
        jid="$new"
        printf '%-7s: %s  (array %s)\n' "${STEPS[$i]}" "$jid" "$(indices_for "${STEPS[$i]}")"
    else
        printf '%-7s: skipped (no tasks%s)\n' "${STEPS[$i]}" \
               "${ONLY:+ for $ONLY}"
    fi
done
echo "Logs: $LOG_DIR"