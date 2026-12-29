#!/usr/bin/env bash
#
# 02_breakpoints.sh - call every structural rearrangement per sample, against
# that sample's OWN parent.
#
#   bash 02_breakpoints.sh --todo       # what still needs running
#   bash 02_breakpoints.sh --parents    # just print the resolved parent map
#   bash 02_breakpoints.sh              # submit an array
#   ONLY=IPO323_WT_18C_R3_SC2 bash 02_breakpoints.sh
#   FORCE=1 bash 02_breakpoints.sh
#   DRY=1 bash 02_breakpoints.sh
#
# Produces, per sample, in $OUT_DIR/<sample>/:
#   <sample>.vsparent.paf   sample as query, its parent as target
#   <sample>.events.tsv     one row per rearrangement
#   <sample>.bp.tsv         one row per coordinate needing read support
#
# Parents are run first (against the reference) because an evolved sample's
# events.tsv is compared to its parent's to separate novel from inherited.
#
# Submits itself; the array task does the work.
#
set -euo pipefail

HERE="${REARR_SCRIPTS:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
[[ -f "$HERE/00_config.sh" ]] || {
    echo "ERROR: no 00_config.sh in $HERE" >&2
    echo "       set REARR_SCRIPTS=<this script's directory>" >&2
    exit 1; }
# shellcheck disable=SC1091
source "$HERE/00_config.sh"

SAMPLES="${REARR_SAMPLE_TABLE:-${SAMPLE_TABLE:-${SAMPLES:-${SAMPLE_TSV:-}}}}"
ASM_DIR="${ASM_DIR:-}"
REF_DIR="${REF_DIR:-$ASM_DIR}"
OUT_DIR="${REARR_OUT:-}"
if [[ -z "$OUT_DIR" && -n "${RESULTS_DIR:-}" ]]; then
    OUT_DIR="$RESULTS_DIR/3_rearrangements"
fi
LOG_DIR="$OUT_DIR/logs"
HELPERS="${HELPERS:-$HERE/helpers}"

MIN_SIZE="${MIN_SIZE:-20000}"      # flagged for manual review at or above this
REPORT_MIN="${REPORT_MIN:-1000}"   # not reported at all below this
PRESET="${PRESET:-asm5}"           # asm20 for the IR0126B/IPO323 cross-strain
THREADS="${THREADS:-8}"
TIME="${TIME:-4:00:00}"
MEM_PER_CPU="${MEM_PER_CPU:-4G}"

miss=()
for v in SAMPLES ASM_DIR OUT_DIR; do [[ -n "${!v}" ]] || miss+=("$v"); done
if (( ${#miss[@]} )); then
    echo "ERROR: could not resolve: ${miss[*]}" >&2
    case " ${miss[*]} " in
      *" SAMPLES "*) echo "  set REARR_SAMPLE_TABLE=<samples tsv>" >&2 ;;
    esac
    case " ${miss[*]} " in
      *" ASM_DIR "*)  echo "  set ASM_DIR=<dir with the .final.fa assemblies>" >&2 ;;
    esac
    case " ${miss[*]} " in
      *" OUT_DIR "*)  echo "  set REARR_OUT=<output dir>" >&2 ;;
    esac
    exit 1
fi
[[ -s "$SAMPLES" ]] || {
    echo "ERROR: samples table not found or empty: $SAMPLES" >&2
    echo "       set REARR_SAMPLE_TABLE=<path> in 00_config.sh" >&2
    exit 1; }
mkdir -p "$OUT_DIR" "$LOG_DIR"

# This table may have no header row. When it does, columns are found by name;
# when it does not, these positions are used. Override in 00_config.sh if the
# layout differs.
COL_SAMPLE="${COL_SAMPLE:-1}"
COL_STRAIN="${COL_STRAIN:-2}"
COL_GENOTYPE="${COL_GENOTYPE:-3}"
COL_ASSEMBLY="${COL_ASSEMBLY:-4}"

samples() { awk 'NF && $1 !~ /^#/ {print $1}' "$SAMPLES"; }

col_of() {   # header name -> column index; positional fallback if no header
    local want="$1" c
    c=$(awk -F'	' -v want="$want" '/^#/ && !d {
        for (i = 1; i <= NF; i++) {
            h = $i; sub(/^#[ 	]*/, "", h); gsub(/^[ 	]+|[ 	]+$/, "", h)
            if (h == want) { print i; d = 1 }
        }
    }' "$SAMPLES")
    if [[ -n "$c" ]]; then printf '%s
' "$c"; return; fi
    case "$want" in
        sample)   printf '%s
' "$COL_SAMPLE" ;;
        strain)   printf '%s
' "$COL_STRAIN" ;;
        genotype) printf '%s
' "$COL_GENOTYPE" ;;
        assembly) printf '%s
' "$COL_ASSEMBLY" ;;
        *)        printf '' ;;   # parent/reference have no positional default
    esac
}

field_of() { awk -F'\t' -v s="$1" -v c="$2" '!/^#/ && $1 == s {print $c; exit}' "$SAMPLES"; }

asm_of() {
    local s="$1" c f
    c=$(col_of assembly)
    if [[ -n "$c" ]]; then
        f=$(field_of "$s" "$c")
        [[ -n "$f" ]] || f="$s.final.fa"
    else
        f="$s.final.fa"
    fi
    [[ "$f" == /* ]] || f="$ASM_DIR/$f"
    printf '%s' "$f"
}

is_parent() { [[ "$1" == *_parent ]]; }

# Which parent a sample descends from. A 'parent' column in the samples table
# wins; otherwise it is derived from the name and the derivation is REPORTED,
# because getting this wrong silently reclassifies every inherited event as
# novel.
parent_of() {
    local s="$1" c p
    c=$(col_of parent); [[ -n "$c" ]] || c=$(col_of parent_sample)
    if [[ -n "$c" ]]; then
        p=$(field_of "$s" "$c")
        if [[ -n "$p" && "$p" != "-" && "$p" != "NA" ]]; then
            printf '%s\tcolumn\n' "$p"; return
        fi
    fi
    if is_parent "$s"; then printf '%s\tis_parent\n' "-"; return; fi
    # IPO323_dim2_18C_R3_SC2 -> strain IPO323, genotype dim2
    # The table has strain and genotype columns; use them rather than
    # re-parsing the sample name, which only works for this naming scheme.
    local strain genotype cs cg
    cs=$(col_of strain); cg=$(col_of genotype)
    [[ -n "$cs" ]] && strain=$(field_of "$s" "$cs")
    [[ -n "$cg" ]] && genotype=$(field_of "$s" "$cg")
    [[ -n "${strain:-}" ]] || strain="${s%%_*}"
    [[ -n "${genotype:-}" ]] || genotype=$(printf '%s' "$s" | awk -F'_' '{print $2}')
    if [[ -s "$(asm_of "${strain}_${genotype}_parent" 2>/dev/null)" ]]; then
        printf '%s\tderived\n' "${strain}_${genotype}_parent"
    elif [[ -s "$(asm_of "${strain}_WT_parent" 2>/dev/null)" ]]; then
        printf '%s\tFALLBACK_WT\n' "${strain}_WT_parent"
    else
        printf '%s\tNOT_FOUND\n' "-"
    fi
}

ref_of() {   # only used for the parents themselves
    local s="$1" c f
    c=$(col_of reference)
    if [[ -n "$c" ]]; then
        f=$(field_of "$s" "$c")
        if [[ -n "$f" && "$f" != "-" ]]; then
            [[ "$f" == /* ]] || f="$REF_DIR/$f"
            printf '%s' "$f"; return
        fi
    fi
    case "$s" in
        IR0126B*) printf '%s' "$REF_DIR/IR0126B_wchr22_+mt.fa" ;;
        *)        printf '%s' "$REF_DIR/IPO323.fa" ;;
    esac
}

# target assembly for a sample: its parent, or the reference if it IS a parent
target_of() {
    local s="$1" p
    p=$(parent_of "$s" | cut -f1)
    if [[ "$p" == "-" ]]; then ref_of "$s"; else asm_of "$p"; fi
}

print_parents() {
    printf '%-26s %-26s %s\n' SAMPLE PARENT SOURCE
    printf '%-26s %-26s %s\n' "-------" "-------" "------"
    local s p src
    for s in $(samples); do
        IFS=$'\t' read -r p src < <(parent_of "$s")
        printf '%-26s %-26s %s\n' "$s" "$p" "$src"
    done
    echo
    echo "SOURCE: column      = taken from the samples table"
    echo "        derived     = <strain>_<genotype>_parent, assembly exists"
    echo "        FALLBACK_WT = no genotype-matched parent assembly; using the WT"
    echo "                      parent. Every dim2-inherited event will be called"
    echo "                      NOVEL. Add a 'parent' column to fix this."
    echo "        is_parent    = compared to the reference instead"
    echo "        NOT_FOUND    = no parent and no WT parent assembly"
}

row_done() { [[ -s "$OUT_DIR/$1/$1.events.tsv" ]]; }

ready() {
    local s="$1"
    [[ -s "$(asm_of "$s")" ]] || return 1
    [[ -s "$(target_of "$s")" ]] || return 1
}

# Parents first: an evolved sample needs its parent's events.tsv to exist.
todo_list() {
    local s
    for s in $(samples); do
        [[ -n "${ONLY:-}" && "$s" != "${ONLY}" ]] && continue
        is_parent "$s" || continue
        ready "$s" || continue
        if [[ -n "${FORCE:-}" ]] || ! row_done "$s"; then echo "$s"; fi
    done
    for s in $(samples); do
        [[ -n "${ONLY:-}" && "$s" != "${ONLY}" ]] && continue
        is_parent "$s" && continue
        ready "$s" || continue
        if [[ -n "${FORCE:-}" ]] || ! row_done "$s"; then echo "$s"; fi
    done
}

case "${1:-}" in
    --todo)    todo_list; exit 0 ;;
    --parents) print_parents; exit 0 ;;
esac

# ---------------------------------------------------------------- submit
if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    print_parents
    # Two samples pointing at the same assembly file means one is a
    # placeholder (the dim2 parents reuse the WT parent assembly), which would
    # produce a duplicate, mislabelled event list.
    dups=$(for s in $(samples); do printf '%s\t%s\n' "$(basename "$(asm_of "$s")")" "$s"; done \
           | sort | awk -F'\t' '{a[$1] = a[$1] " " $2} END {
                 for (k in a) { n = split(a[k], p, " ")
                     if (n > 1) printf "%s <-%s\n", k, a[k] } }')
    if [[ -n "$dups" ]]; then
        echo
        echo "NOTE: samples sharing one assembly file:"
        printf '%s\n' "$dups" | sed 's/^/        /'
        echo "      Each will be analysed separately against the same sequence,"
        echo "      giving duplicate event lists under different sample names."
        echo "      Drop the placeholder rows from REARR_SAMPLE_TABLE."
        echo
    fi
    mapfile -t TODO < <(todo_list)
    for s in $(samples); do
        ready "$s" || echo "  not ready: $s (missing its own or its target assembly)"
    done
    echo "Tasks: ${#TODO[@]}"
    (( ${#TODO[@]} )) || { echo "nothing to do"; exit 0; }

    # Refuse to submit on an unresolved parent: a wrong target silently turns
    # inherited events into novel ones, which is worse than not running.
    bad=0
    for s in "${TODO[@]}"; do
        src=$(parent_of "$s" | cut -f2)
        if [[ "$src" == NOT_FOUND ]]; then
            echo "ERROR: $s has no parent and no reference assembly" >&2; bad=1
        fi
    done
    (( bad == 0 )) || { echo "Nothing submitted." >&2; exit 1; }

    for s in "${TODO[@]}"; do printf '  %s\n' "$s"; done
    LIST="$OUT_DIR/.todo.$(date +%s).txt"
    printf '%s\n' "${TODO[@]}" > "$LIST"
    if [[ -n "${DRY:-}" ]]; then
        echo "DRY set: nothing submitted. Task list at $LIST"; exit 0
    fi

    # Parents must finish before the samples that compare to them, so the
    # parents go in one array and the rest depend on it.
    mapfile -t PAR < <(printf '%s\n' "${TODO[@]}" | grep -c . >/dev/null; \
                       for s in "${TODO[@]}"; do is_parent "$s" && echo "$s"; done)
    n_par=${#PAR[@]}
    n_all=${#TODO[@]}
    self="$HERE/$(basename "${BASH_SOURCE[0]}")"
    dep=""
    if (( n_par > 0 )); then
        jid=$(sbatch --parsable --job-name=rearr_parents \
            --array="1-${n_par}" \
            --time="$TIME" --cpus-per-task="$THREADS" --mem-per-cpu="$MEM_PER_CPU" \
            --output="$LOG_DIR/rearr_%A_%a.log" \
            --export=ALL,TODO_LIST="$LIST",REARR_SCRIPTS="$HERE" "$self")
        echo "submitted parents: $jid  (tasks 1-$n_par)"
        dep="--dependency=afterok:$jid"
    fi
    if (( n_all > n_par )); then
        jid2=$(sbatch --parsable --job-name=rearr_samples \
            --array="$((n_par + 1))-${n_all}" \
            --time="$TIME" --cpus-per-task="$THREADS" --mem-per-cpu="$MEM_PER_CPU" \
            --output="$LOG_DIR/rearr_%A_%a.log" \
            $dep \
            --export=ALL,TODO_LIST="$LIST",REARR_SCRIPTS="$HERE" "$self")
        echo "submitted samples: $jid2  (tasks $((n_par + 1))-$n_all)"
    fi
    echo "logs: $LOG_DIR/rearr_*.log"
    exit 0
fi

# ---------------------------------------------------------------- task
LIST="${TODO_LIST:?TODO_LIST not set}"
SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[[ -n "$SAMPLE" ]] || { echo "ERROR: no task at index $SLURM_ARRAY_TASK_ID" >&2; exit 1; }

ASM=$(asm_of "$SAMPLE")
TGT=$(target_of "$SAMPLE")
IFS=$'\t' read -r PARENT PSRC < <(parent_of "$SAMPLE")
S_OUT="$OUT_DIR/$SAMPLE"
mkdir -p "$S_OUT"
PAF="$S_OUT/$SAMPLE.vsparent.paf"

echo "=============================================================="
echo " $SAMPLE   (array task ${SLURM_ARRAY_TASK_ID})"
echo "=============================================================="
echo "  assembly : $ASM"
echo "  target   : $TGT"
echo "  parent   : $PARENT   [$PSRC]"
if [[ "$PSRC" == FALLBACK_WT ]]; then
    echo "  WARNING: no genotype-matched parent assembly; events inherited from"
    echo "           the dim2 parent will be reported as NOVEL." >&2
fi
echo "  preset   : $PRESET"
echo

load_tools

command -v minimap2 >/dev/null || { echo "ERROR: minimap2 not on PATH" >&2; exit 1; }
[[ -n "${PY_BIN:-}" ]] || { echo "ERROR: no python found" >&2; exit 1; }
CALLER="$HELPERS/call_rearrangements.py"
[[ -f "$CALLER" ]] || { echo "ERROR: not found: $CALLER" >&2; exit 1; }

# minimap2 target query: the sample is the QUERY, so 'self' coordinates in the
# breakpoints file are in the sample's own assembly.
if [[ -s "$PAF" && -z "${FORCE:-}" ]]; then
    echo "PAF exists, reusing: $PAF"
else
    set -x
    minimap2 -x "$PRESET" -c --cs -t "$THREADS" \
        --secondary=no \
        "$TGT" "$ASM" > "$PAF.tmp"
    set +x
    mv "$PAF.tmp" "$PAF"
fi
[[ -s "$PAF" ]] || { echo "ERROR: empty PAF: $PAF" >&2; exit 1; }
echo "PAF: $(wc -l < "$PAF") alignment blocks"
echo

PARENT_ARG=()
if [[ "$PARENT" != "-" ]]; then
    pev="$OUT_DIR/$PARENT/$PARENT.events.tsv"
    if [[ -s "$pev" ]]; then
        PARENT_ARG=(--parent "$pev")
        echo "comparing against parent events: $pev"
    else
        echo "WARNING: no events.tsv for $PARENT yet - every event will be" >&2
        echo "         reported with origin '-' rather than novel/inherited." >&2
    fi
fi

set -x
"$PY_BIN" "$CALLER" "$PAF" \
    --sample "$SAMPLE" \
    --min-size "$MIN_SIZE" \
    --report-min "$REPORT_MIN" \
    --out "$S_OUT/$SAMPLE.events.tsv" \
    --breakpoints "$S_OUT/$SAMPLE.bp.tsv" \
    ${PARENT_ARG[@]+"${PARENT_ARG[@]}"}
set +x

echo
echo "done: $SAMPLE"