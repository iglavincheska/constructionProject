#!/usr/bin/env bash
#
# 01_hicberg.sh - hicberg pipeline, one task per sample.
#
# Reuses the trimmed reads from the HiCExplorer pipeline's 01_trim.sh
# (<sample>/lib<N>_R{1,2}P.fq.gz) and runs hicberg's own mapping and matrix
# building instead of bwa + hicBuildMatrix.
#
#   bash 01_hicberg.sh --todo       # samples that still need running
#   bash 01_hicberg.sh              # submit an array for those
#   ONLY=IPO323_WT_18C_R3_SC2 bash 01_hicberg.sh
#   FORCE=1 bash 01_hicberg.sh
#   DRY=1 bash 01_hicberg.sh        # print the commands, submit nothing
#
# Resuming a run that died part-way, instead of starting over:
#   START_STAGE=rescue bash 01_hicberg.sh     # stages: fastq bam groups
#   EXIT_STAGE=stats   bash 01_hicberg.sh     #         build stats rescue final
#
# Submits itself; the array task does the work.
#
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "/cluster/scratch/iglavinchesk/WP3/HPC_analysis/1_hic/1_scripts/00_config.sh"

# 00_config.sh names this differently across the pipelines; try the plausible
# ones rather than demanding one.
SAMPLES="${HIC_SAMPLE_TABLE:-${SAMPLE_TABLE:-${SAMPLES:-${SAMPLE_TSV:-\
${SAMPLES_TSV:-${HIC_SAMPLES:-${SAMPLE_SHEET:-${SAMPLE_FILE:-${TABLE:-}}}}}}}}}"
TRIM_DIR="${TRIM_DIR:-}"
ASM_DIR="${ASM_DIR:-}"
# Shares 00_config.sh with the HiCExplorer pipeline, so OUT_DIR there is that
# pipeline's results root - writing into it would mix the two. Default to a
# sibling of the trim directory instead.
OUT_DIR="${HICBERG_OUT:-}"
if [[ -z "$OUT_DIR" && -n "${TRIM_DIR:-}" ]]; then
    OUT_DIR="$(dirname "$TRIM_DIR")/6_hicberg2self_v2"
fi
LOG_DIR="$OUT_DIR/logs"   # not the shared LOG_DIR: keep the two routes apart
HICBERG_ENV="${HICBERG_ENV:-hicberg}"
THREADS="${THREADS:-16}"
TIME="${TIME:-24:00:00}"
MEM_PER_CPU="${MEM_PER_CPU:-4G}"
HICBERG_ARGS="${HICBERG_ARGS:-}"

miss=()
for v in SAMPLES TRIM_DIR ASM_DIR OUT_DIR; do
    [[ -n "${!v}" ]] || miss+=("$v")
done
if (( ${#miss[@]} )); then
    echo "ERROR: could not resolve: ${miss[*]}" >&2
    case " ${miss[*]} " in
        *" SAMPLES "*) echo "  samples table: set HIC_SAMPLE_TABLE=<path>, or tell me \
what 00_config.sh calls it" >&2 ;;
    esac
    case " ${miss[*]} " in
        *" TRIM_DIR "*) echo "  trimmed reads: set TRIM_DIR=<dir containing \
<sample>/lib*_R1P.fq.gz>" >&2 ;;
    esac
    case " ${miss[*]} " in
        *" ASM_DIR "*)  echo "  assemblies:    set ASM_DIR=<dir with the .final.fa files>" >&2 ;;
    esac
    case " ${miss[*]} " in
        *" OUT_DIR "*)  echo "  output:        set HICBERG_OUT=<dir>" >&2 ;;
    esac
    exit 1
fi
# Never share a results root with the HiCExplorer pipeline.
if [[ -n "${HICEXPLORER_OUT:-}" && "$OUT_DIR" == "$HICEXPLORER_OUT" ]]; then
    echo "ERROR: OUT_DIR is the HiCExplorer results root; set HICBERG_OUT" >&2
    exit 1
fi
mkdir -p "$OUT_DIR" "$LOG_DIR"

samples() { awk 'NF && $1 !~ /^#/ {print $1}' "$SAMPLES"; }

# column index by header name, so the two table layouts both work
col_of() {
    awk -F'\t' -v want="$1" '/^#/ && !d {
        for (i = 1; i <= NF; i++) {
            h = $i; sub(/^#[ \t]*/, "", h); gsub(/^[ \t]+|[ \t]+$/, "", h)
            if (h == want) { print i; d = 1 }
        }
    }' "$SAMPLES"
}

field_of() {  # sample column_index
    awk -F'\t' -v s="$1" -v c="$2" '!/^#/ && $1 == s {print $c; exit}' "$SAMPLES"
}

libs_of() {   # sample -> sorted library indices present as trimmed reads
    local s="$1" f n
    for f in "$TRIM_DIR/$s"/lib*_R1P.fq.gz; do
        [[ -e "$f" ]] || continue
        n=$(basename "$f"); n="${n#lib}"; n="${n%%_*}"
        echo "$n"
    done | sort -n
}

read_of() {   # sample lib mate -> the one trimmed file
    local f="$TRIM_DIR/$1/lib$2_R$3P.fq.gz"
    [[ -s "$f" ]] || { printf 'MISSING:%s' "$f"; return 1; }
    printf '%s' "$f"
}

row_done() { [[ -f "$OUT_DIR/$1/lib$2/.hicberg.done" ]]; }

ready() {
    local s="$1"
    local casm; casm=$(col_of assembly)
    [[ -n "$casm" ]] || return 1
    local asm; asm=$(field_of "$s" "$casm")
    [[ "$asm" == /* ]] || asm="$ASM_DIR/$asm"
    [[ -s "$asm" ]] || return 1
    [[ -n "$(libs_of "$s")" ]] || return 1
}

# One task per (sample, library), matching the HiCExplorer pipeline's trim
# granularity, so a bad library stays visible and droppable.
todo_list() {
    local s i
    for s in $(samples); do
        [[ -n "${ONLY:-}" && "$s" != "${ONLY}" ]] && continue
        ready "$s" || continue
        while read -r i; do
            [[ -z "$i" ]] && continue
            if [[ -n "${FORCE:-}" ]] || ! row_done "$s" "$i"; then
                printf '%s\t%s\n' "$s" "$i"
            fi
        done < <(libs_of "$s")
    done
}

if [[ "${1:-}" == "--todo" ]]; then todo_list; exit 0; fi

# Clear out part-finished output so a rerun starts clean, WITHOUT touching
# anything that completed. Only a directory whose .hicberg.done is absent is
# removed; globbing the output and deleting it is what cost the finished
# batch last time.
clean_failed() {
    local s i d n=0
    for s in $(samples); do
        [[ -n "${ONLY:-}" && "$s" != "${ONLY}" ]] && continue
        for d in "$OUT_DIR/$s"/lib*; do
            [[ -d "$d" ]] || continue
            i=$(basename "$d"); i="${i#lib}"
            if row_done "$s" "$i"; then
                printf '  keep   %-26s lib%s\n' "$s" "$i"
            else
                printf '  remove %-26s lib%s\n' "$s" "$i"
                [[ -n "${DRY:-}" ]] || rm -rf -- "$d"
                n=$((n+1))
            fi
        done
    done
    if [[ -n "${DRY:-}" ]]; then
        echo "DRY set: $n would be removed, nothing deleted."
    else
        echo "removed $n incomplete; completed runs untouched."
    fi
}
if [[ "${1:-}" == "--clean-failed" ]]; then clean_failed; exit 0; fi

# ---------------------------------------------------------------- submit
if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    mapfile -t TODO < <(todo_list)
    for s in $(samples); do
        ready "$s" || echo "  not ready: $s (no final assembly, or no trimmed reads)"
    done
    echo "Tasks (sample x library): ${#TODO[@]}"
    (( ${#TODO[@]} )) || { echo "nothing to do"; exit 0; }

    # Preflight: resolve every read file now, not in the job.
    rc=0
    for row in "${TODO[@]}"; do
        IFS=$'\t' read -r s i <<< "$row"
        for m in 1 2; do
            r=$(read_of "$s" "$i" "$m") || true
            case "$r" in MISSING:*) echo "ERROR: ${r#MISSING:}" >&2; rc=1 ;; esac
        done
    done
    (( rc == 0 )) || { echo "Nothing submitted." >&2; exit 1; }
    for row in "${TODO[@]}"; do
        IFS=$'\t' read -r s i <<< "$row"
        printf '  %-26s lib%s\n' "$s" "$i"
    done

    LIST="$OUT_DIR/.todo.$(date +%s).txt"
    printf '%s\n' "${TODO[@]}" > "$LIST"
    if [[ -n "${DRY:-}" ]]; then
        echo "DRY set: nothing submitted. Task list at $LIST"
        exit 0
    fi
    jid=$(sbatch --parsable \
        --job-name=hicberg \
        --array="1-${#TODO[@]}" \
        --time="$TIME" --cpus-per-task="$THREADS" --mem-per-cpu="$MEM_PER_CPU" \
        --output="$LOG_DIR/hicberg_%A_%a.log" \
        --export=ALL,TODO_LIST="$LIST" \
        "$HERE/$(basename "${BASH_SOURCE[0]}")")
    echo "submitted: $jid"
    echo "logs: $LOG_DIR/hicberg_${jid}_*.log"
    exit 0
fi

# ---------------------------------------------------------------- task
LIST="${TODO_LIST:?TODO_LIST not set}"
IFS=$'\t' read -r SAMPLE LIB < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[[ -n "$SAMPLE" && -n "$LIB" ]] || {
    echo "ERROR: no task at index $SLURM_ARRAY_TASK_ID" >&2; exit 1; }

SAMP_OUT="$OUT_DIR/$SAMPLE/lib$LIB"
mkdir -p "$SAMP_OUT"

# Scratch, not /tmp: the compute nodes' /tmp is small and the admins object.
export TMPDIR="${TMPDIR_SCRATCH:-/cluster/scratch/$USER/tmp}"
mkdir -p "$TMPDIR"
export TMP="$TMPDIR" TEMP="$TMPDIR"

casm=$(col_of assembly); cenz=$(col_of enzymes)
[[ -n "$cenz" ]] || cenz=$(col_of hic_enzyme)
ASM=$(field_of "$SAMPLE" "$casm")
[[ "$ASM" == /* ]] || ASM="$ASM_DIR/$ASM"
ENZ=$(field_of "$SAMPLE" "$cenz")

R1=$(read_of "$SAMPLE" "$LIB" 1) || { echo "ERROR: $R1" >&2; exit 1; }
R2=$(read_of "$SAMPLE" "$LIB" 2) || { echo "ERROR: $R2" >&2; exit 1; }

# hicberg takes enzyme NAMES; the samples table holds recognition SITES
# (HiCExplorer wants those). Translate, and pass anything already a name
# straight through.
enzyme_name() {
    local e; e=$(printf '%s' "$1" | tr '[:lower:]' '[:upper:]')
    case "$e" in
        GATC)   echo "${GATC_AS:-DpnII}" ;;   # also MboI / Sau3AI - same site
        GANTC)  echo HinfI ;;
        CTNAG)  echo DdeI ;;
        TTAA)   echo MseI ;;
        AAGCTT) echo HindIII ;;
        CCATGG) echo NcoI ;;
        GGCC)   echo HaeIII ;;
        CATG)   echo NlaIII ;;
        GCGC)   echo HhaI ;;
        CCGG)   echo HpaII ;;
        *)
            # Only all-ACGTN looks like an unmapped site; otherwise assume a name.
            if printf '%s' "$e" | grep -qE '^[ACGTN]+$'; then
                echo "UNMAPPED:$1"
            else
                printf '%s' "$1"
            fi ;;
    esac
}

ENZ_NAMES=(); ENZ_SHOWN=()
IFS=',' read -r -a _enz <<< "$ENZ"
for e in "${_enz[@]}"; do
    [[ -n "$e" ]] || continue
    n=$(enzyme_name "$e")
    if [[ "$n" == UNMAPPED:* ]]; then
        echo "ERROR: no enzyme name known for site '${n#UNMAPPED:}'." >&2
        echo "       Add it to enzyme_name(), or put names in the samples table." >&2
        exit 1
    fi
    ENZ_NAMES+=("$n")
    ENZ_SHOWN+=("$e -> $n")
done

# Repeated -e is NOT additive in this build of hicberg: it overwrites, so only
# the last enzyme survives (its log echoes "enzyme: MseI" for four -e flags).
# Pass them as one comma-separated value instead, and CHECK hicberg's own
# "enzyme:" log line echoes all of them.
ENZ_ARGS=(-e "$(IFS=,; echo "${ENZ_NAMES[*]}")")

echo "=============================================================="
echo " $SAMPLE  lib$LIB   (array task ${SLURM_ARRAY_TASK_ID})"
echo "=============================================================="
echo "  assembly : $ASM"
echo "  library  : lib$LIB of $(libs_of "$SAMPLE" | tr '\n' ' ')"
echo "  enzymes  : ${ENZ_SHOWN[*]}"
echo "  passed as: ${ENZ_ARGS[*]}"
echo "  output   : $SAMP_OUT"
echo

# If 00_config.sh already put hicberg on PATH, leave it alone. Otherwise
# activate here - sourcing the hook first, because a bare 'conda activate' in
# a batch shell gives "CondaError: Run 'conda init' before 'conda activate'".
if ! command -v hicberg >/dev/null; then
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$HICBERG_ENV"
fi
command -v hicberg >/dev/null || {
    echo "ERROR: hicberg not on PATH after activating $HICBERG_ENV" >&2
    exit 1; }

# One binding for the core count, and the BLAS/OpenMP vars set from it. Left
# unset, the numeric libraries each pick their own and the job sits at ~50%
# of the cores it reserved.
NCPU="${SLURM_CPUS_PER_TASK:-$THREADS}"
export OMP_NUM_THREADS="$NCPU"
export MKL_NUM_THREADS="$NCPU"
export OPENBLAS_NUM_THREADS="$NCPU"
export NUMEXPR_NUM_THREADS="$NCPU"

# Resume part-way instead of from the top. Nothing is passed when unset, so
# the default remains a full run.
STAGE_ARGS=()
[[ -n "${START_STAGE:-}" ]] && STAGE_ARGS+=(--start-stage "$START_STAGE")
[[ -n "${EXIT_STAGE:-}"  ]] && STAGE_ARGS+=(--exit-stage  "$EXIT_STAGE")
(( ${#STAGE_ARGS[@]} )) && echo "  stages   : ${STAGE_ARGS[*]}"

set -x
hicberg pipeline \
    "${ENZ_ARGS[@]}" \
    -o "$SAMP_OUT" \
    ${HICBERG_ARGS} \
    "${STAGE_ARGS[@]+"${STAGE_ARGS[@]}"}" \
    --cpus "$NCPU" \
    --mapq 30 \
    --bin_size 500 \
    --max_alignment 50 \
    "$ASM" \
    "$R1" \
    "$R2"
set +x

# A marker with content, so a zero-byte file from an interrupted run is
# distinguishable from a real completion.
{ date -Is; echo "sample=$SAMPLE lib=$LIB"; } > "$SAMP_OUT/.hicberg.done"
echo "done: $SAMPLE lib$LIB"