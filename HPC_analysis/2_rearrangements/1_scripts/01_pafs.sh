#!/usr/bin/env bash
#
# 01_pafs.sh - the assembly alignments every later step reads.
#
#   bash 01_pafs.sh --todo
#   bash 01_pafs.sh
#   ONLY=IPO323_WT_18C_R3_SC2 bash 01_pafs.sh
#   FORCE=1 bash 01_pafs.sh
#   DRY=1 bash 01_pafs.sh
#
# Per sample, in $OUT_DIR/<sample>/:
#   <sample>.vsparent.paf   sample (query) vs its own parent (target)
#                           -> 02_breakpoints.sh, classify_dups.py
#   <sample>.vsref.paf      sample (query) vs the published reference
#                           -> coordinate liftover, cross-strain comparison
#
# The sample is always the QUERY, so query coordinates are in the sample's own
# assembly. 02_breakpoints.sh depends on that: it is what makes the 'self'
# rows of the breakpoints table meaningful.
#
# 02_breakpoints.sh will make its own vsparent.paf if this step has not run,
# at the same path, so running this first is an optimisation and a way to
# share the alignments with 2_annotations - not a prerequisite.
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

PRESET="${PRESET:-asm5}"
# Cross-strain (IPO323 vs IR0126B) needs the looser preset; same-strain does not.
PRESET_REF="${PRESET_REF:-$PRESET}"
THREADS="${THREADS:-1}"
TIME="${TIME:-00:10:00}"
MEM_PER_CPU="${MEM_PER_CPU:-2G}"

miss=()
for v in SAMPLES ASM_DIR OUT_DIR; do [[ -n "${!v}" ]] || miss+=("$v"); done
if (( ${#miss[@]} )); then
    echo "ERROR: could not resolve: ${miss[*]}" >&2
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
    if [[ -n "$c" ]]; then f=$(field_of "$s" "$c"); fi
    [[ -n "${f:-}" ]] || f="$s.final.fa"
    [[ "$f" == /* ]] || f="$ASM_DIR/$f"
    printf '%s\n' "$f"
}

is_parent() { [[ "$1" == *_parent ]]; }

parent_of() {
    local s="$1" c p
    c=$(col_of parent); [[ -n "$c" ]] || c=$(col_of parent_sample)
    if [[ -n "$c" ]]; then
        p=$(field_of "$s" "$c")
        if [[ -n "$p" && "$p" != "-" && "$p" != "NA" ]]; then printf '%s\n' "$p"; return; fi
    fi
    if is_parent "$s"; then printf -- '-\n'; return; fi
    # The table has strain and genotype columns; use them rather than
    # re-parsing the sample name, which only works for this naming scheme.
    local strain genotype cs cg
    cs=$(col_of strain); cg=$(col_of genotype)
    [[ -n "$cs" ]] && strain=$(field_of "$s" "$cs")
    [[ -n "$cg" ]] && genotype=$(field_of "$s" "$cg")
    [[ -n "${strain:-}" ]] || strain="${s%%_*}"
    [[ -n "${genotype:-}" ]] || genotype=$(printf '%s' "$s" | awk -F'_' '{print $2}')
    if [[ -s "$(asm_of "${strain}_${genotype}_parent")" ]]; then
        printf '%s\n' "${strain}_${genotype}_parent"
    elif [[ -s "$(asm_of "${strain}_WT_parent")" ]]; then
        printf '%s\n' "${strain}_WT_parent"
    else
        printf -- '-\n'
    fi
}

ref_of() {
    local s="$1" c f
    c=$(col_of reference)
    if [[ -n "$c" ]]; then
        f=$(field_of "$s" "$c")
        if [[ -n "$f" && "$f" != "-" ]]; then
            [[ "$f" == /* ]] || f="$REF_DIR/$f"
            printf '%s\n' "$f"; return
        fi
    fi
    case "$s" in
        IR0126B*) printf '%s\n' "$REF_DIR/IR0126B_wchr22_+mt.fa" ;;
        *)        printf '%s\n' "$REF_DIR/IPO323.fa" ;;
    esac
}

want_paf() {   # sample -> lines of "tag<TAB>target<TAB>preset"
    local s="$1" p t
    p=$(parent_of "$s")
    if [[ "$p" != "-" ]]; then
        printf 'vsparent\t%s\t%s\n' "$(asm_of "$p")" "$PRESET"
    fi
    t=$(ref_of "$s")
    [[ -n "$t" ]] && printf 'vsref\t%s\t%s\n' "$t" "$PRESET_REF"
}

row_done() {
    local s="$1" tag tgt pre
    while IFS=$'\t' read -r tag tgt pre; do
        [[ -z "$tag" ]] && continue
        [[ -s "$OUT_DIR/$s/$s.$tag.paf" ]] || return 1
    done < <(want_paf "$s")
    return 0
}

ready() {
    local s="$1" tag tgt pre n=0
    [[ -s "$(asm_of "$s")" ]] || return 1
    while IFS=$'\t' read -r tag tgt pre; do
        [[ -z "$tag" ]] && continue
        [[ -s "$tgt" ]] && n=$(( n + 1 ))
    done < <(want_paf "$s")
    (( n > 0 ))
}

todo_list() {
    local s
    for s in $(samples); do
        [[ -n "${ONLY:-}" && "$s" != "${ONLY}" ]] && continue
        ready "$s" || continue
        if [[ -n "${FORCE:-}" ]] || ! row_done "$s"; then echo "$s"; fi
    done
}

if [[ "${1:-}" == "--todo" ]]; then todo_list; exit 0; fi

# ---------------------------------------------------------------- submit
if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    mapfile -t TODO < <(todo_list)
    for s in $(samples); do
        ready "$s" || echo "  not ready: $s (no assembly, or no parent and no reference)"
    done
    echo "Tasks: ${#TODO[@]}"
    (( ${#TODO[@]} )) || { echo "nothing to do"; exit 0; }
    for s in "${TODO[@]}"; do
        printf '  %-26s' "$s"
        while IFS=$'\t' read -r tag tgt pre; do
            [[ -z "$tag" ]] && continue
            printf ' %s(%s)' "$tag" "$pre"
        done < <(want_paf "$s")
        printf '\n'
    done
    LIST="$OUT_DIR/.pafs.$(date +%s).txt"
    printf '%s\n' "${TODO[@]}" > "$LIST"
    if [[ -n "${DRY:-}" ]]; then
        echo "DRY set: nothing submitted. Task list at $LIST"; exit 0
    fi
    jid=$(sbatch --parsable --job-name=rearr_pafs \
        --array="1-${#TODO[@]}" \
        --time="$TIME" --cpus-per-task="$THREADS" --mem-per-cpu="$MEM_PER_CPU" \
        --output="$LOG_DIR/pafs_%A_%a.log" \
        --export=ALL,TODO_LIST="$LIST",REARR_SCRIPTS="$HERE" \
        "$HERE/$(basename "${BASH_SOURCE[0]}")")
    echo "submitted: $jid"
    echo "logs: $LOG_DIR/pafs_${jid}_*.log"
    exit 0
fi

# ---------------------------------------------------------------- task
LIST="${TODO_LIST:?TODO_LIST not set}"
SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[[ -n "$SAMPLE" ]] || { echo "ERROR: no task at index $SLURM_ARRAY_TASK_ID" >&2; exit 1; }

ASM=$(asm_of "$SAMPLE")
S_OUT="$OUT_DIR/$SAMPLE"
mkdir -p "$S_OUT"

echo "=============================================================="
echo " $SAMPLE   (array task ${SLURM_ARRAY_TASK_ID})"
echo "=============================================================="
echo "  assembly : $ASM"
echo "  parent   : $(parent_of "$SAMPLE")"
echo

load_tools

command -v minimap2 >/dev/null || { echo "ERROR: minimap2 not on PATH" >&2; exit 1; }

made=0
while IFS=$'\t' read -r tag tgt pre; do
    [[ -z "$tag" ]] && continue
    out="$S_OUT/$SAMPLE.$tag.paf"
    if [[ ! -s "$tgt" ]]; then
        echo "  skip $tag: target missing ($tgt)" >&2
        continue
    fi
    if [[ -s "$out" && -z "${FORCE:-}" ]]; then
        echo "  $tag: exists, reusing ($(wc -l < "$out") blocks)"
        continue
    fi
    echo "  $tag: $(basename "$tgt")  [$pre]"
    set -x
    minimap2 -x "$pre" -c --cs -t "$THREADS" --secondary=no \
        "$tgt" "$ASM" > "$out.tmp"
    set +x
    mv "$out.tmp" "$out"
    echo "    -> $out  ($(wc -l < "$out") blocks)"
    made=$(( made + 1 ))
done < <(want_paf "$SAMPLE")

echo
echo "done: $SAMPLE ($made alignment(s) made)"