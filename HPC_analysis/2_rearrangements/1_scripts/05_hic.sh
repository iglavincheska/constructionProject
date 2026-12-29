#!/usr/bin/env bash
#
# 05_hic.sh - orthogonal Hi-C evidence for the events flagged for review.
#
# Read support says a junction exists in the DNA. Hi-C says the two loci are
# in contact far more than their separation explains, which is independent of
# the assembly and of the short-read mapping, and is the evidence a reviewer
# will ask for on a translocation.
#
#   bash 05_hic.sh --todo
#   bash 05_hic.sh
#   ONLY=IPO323_WT_18C_R3_SC2 bash 05_hic.sh
#   ALL=1 bash 05_hic.sh          # every event, not just the flagged ones
#   FORCE=1 bash 05_hic.sh
#
# Per sample, in $OUT_DIR/<sample>/:
#   <sample>.hic_contacts.tsv   observed, expected, enrichment per pair
#   <sample>.hic/<event>.png    the contact map around each pair (if plotting
#                               is available)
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
OUT_DIR="${REARR_OUT:-}"
if [[ -z "$OUT_DIR" && -n "${RESULTS_DIR:-}" ]]; then
    OUT_DIR="$RESULTS_DIR/3_rearrangements"
fi
LOG_DIR="$OUT_DIR/logs"
HELPERS="${HELPERS:-$HERE/helpers}"

# The matrix must be the sample's reads mapped onto its PARENT assembly
# (the 2parent matrices), because the events table carries parent
# coordinates. A novel junction then shows as contact between two parent loci
# that the parent itself keeps far apart.
#
# A 2self matrix cannot answer this: in the sample's own assembly the two
# sides of a junction are adjacent, so their contact is high whether the join
# is real or an assembly error. Pointing this at 6_hicberg2self gives a table
# of meaningless enrichments, not a weaker result.
HIC_MATRIX_DIR="${HIC_PARENT_MATRIX_DIR:-${HIC_MATRIX_DIR:-}}"
# Tried in order; the first that exists wins. %s is the sample name.
HIC_MATRIX_PATTERNS="${HIC_MATRIX_PATTERNS:-%s.cool %s.mcool %s_500.h5 %s.h5 %s/matrix.cool}"

WINDOW="${HIC_WINDOW:-20000}"        # bp either side of each breakpoint
SAMPLES_N="${HIC_SAMPLES:-50}"       # random pairs for the expected value
MIN_ENRICH="${HIC_MIN_ENRICH:-2.0}"
PLOT="${PLOT:-1}"                    # 0 to skip the PNGs
THREADS="${THREADS:-2}"
TIME="${TIME:-2:00:00}"
MEM_PER_CPU="${MEM_PER_CPU:-8G}"

miss=()
for v in SAMPLES OUT_DIR HIC_MATRIX_DIR; do [[ -n "${!v}" ]] || miss+=("$v"); done
if (( ${#miss[@]} )); then
    echo "ERROR: could not resolve: ${miss[*]}" >&2
    case " ${miss[*]} " in
      *" HIC_MATRIX_DIR "*)
        echo "  set HIC_PARENT_MATRIX_DIR=<dir with the 2parent matrices>" >&2
        echo "  and HIC_MATRIX_PATTERNS if they are not named <sample>.cool" >&2
        echo "  NOT the 2self matrices - see the comment in this script" >&2 ;;
    esac
    exit 1
fi
[[ -f "$HELPERS/hic_contact.py" ]] || {
    echo "ERROR: not found: $HELPERS/hic_contact.py" >&2; exit 1; }
[[ -s "$SAMPLES" ]] || {
    echo "ERROR: samples table not found or empty: $SAMPLES" >&2
    echo "       set REARR_SAMPLE_TABLE=<path> in 00_config.sh" >&2
    exit 1; }
mkdir -p "$OUT_DIR" "$LOG_DIR"

samples() { awk 'NF && $1 !~ /^#/ {print $1}' "$SAMPLES"; }

matrix_of() {   # sample -> first matching matrix path, or nothing
    # Every %s in the pattern becomes the sample name, so a nested layout
    # like <sample>/<sample>_bin5kb.h5 works. printf cannot do this: with
    # more arguments than conversions it repeats the whole format.
    local s="$1" pat f
    for pat in $HIC_MATRIX_PATTERNS; do
        f="$HIC_MATRIX_DIR/${pat//%s/$s}"
        [[ -e "$f" ]] && { printf '%s\n' "$f"; return; }
    done
}

events_of() { printf '%s\n' "$OUT_DIR/$1/$1.events.tsv"; }

ready() {
    local s="$1"
    [[ -s "$(events_of "$s")" ]] || return 1
    [[ -n "$(matrix_of "$s")" ]] || return 1
}
row_done() { [[ -s "$OUT_DIR/$1/$1.hic_contacts.tsv" ]]; }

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
    for s in $(samples); do
        if ! ready "$s"; then
            r=""
            [[ -s "$(events_of "$s")" ]] || r="no events.tsv (run 02 first)"
            [[ -n "$(matrix_of "$s")" ]] || r="${r:+$r; }no matrix in $HIC_MATRIX_DIR"
            echo "  not ready: $s ($r)"
        else
            printf '  %-26s %s\n' "$s" "$(matrix_of "$s")"
        fi
    done
    mapfile -t TODO < <(todo_list)
    echo "Tasks: ${#TODO[@]}"
    (( ${#TODO[@]} )) || { echo "nothing to do"; exit 0; }
    LIST="$OUT_DIR/.hic.$(date +%s).txt"
    printf '%s\n' "${TODO[@]}" > "$LIST"
    if [[ -n "${DRY:-}" ]]; then
        echo "DRY set: nothing submitted. Task list at $LIST"; exit 0
    fi
    jid=$(sbatch --parsable --job-name=rearr_hic \
        --array="1-${#TODO[@]}" \
        --time="$TIME" --cpus-per-task="$THREADS" --mem-per-cpu="$MEM_PER_CPU" \
        --output="$LOG_DIR/hic_%A_%a.log" \
        --export=ALL,TODO_LIST="$LIST",REARR_SCRIPTS="$HERE" \
        "$HERE/$(basename "${BASH_SOURCE[0]}")")
    echo "submitted: $jid"
    echo "logs: $LOG_DIR/hic_${jid}_*.log"
    exit 0
fi

# ---------------------------------------------------------------- task
LIST="${TODO_LIST:?TODO_LIST not set}"
SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[[ -n "$SAMPLE" ]] || { echo "ERROR: no task at index $SLURM_ARRAY_TASK_ID" >&2; exit 1; }

S_OUT="$OUT_DIR/$SAMPLE"
EVENTS=$(events_of "$SAMPLE")
MATRIX=$(matrix_of "$SAMPLE")
mkdir -p "$S_OUT/$SAMPLE.hic"

echo "=============================================================="
echo " $SAMPLE   (array task ${SLURM_ARRAY_TASK_ID})"
echo "=============================================================="
echo "  events  : $EVENTS"
echo "  matrix  : $MATRIX"
case "$MATRIX" in
  *2self*|*self*)
    echo "  WARNING: that path looks like a 2self matrix. The events table is" >&2
    echo "           in PARENT coordinates, so the enrichments will be" >&2
    echo "           meaningless. Point HIC_PARENT_MATRIX_DIR at the 2parent" >&2
    echo "           matrices, or pass HIC_ALLOW_SELF=1 if this really is" >&2
    echo "           parent-mapped despite the name." >&2
    [[ -n "${HIC_ALLOW_SELF:-}" ]] || exit 1 ;;
esac
echo "  window  : ${WINDOW} bp either side, ${SAMPLES_N} samples for expected"
echo

# hicmatrix/cooler live in the hicexplorer env, not the one steps 1-4 use.
REARR_CONDA_ENV="${HIC_CONDA_ENV:-${REARR_CONDA_ENV:-}}"
load_tools
# after load_tools: PY_BIN is only exported there
PY="${PY_BIN:-python3}"
[[ -n "$PY" ]] || { echo "ERROR: no python found" >&2; exit 1; }

# Which events to test. GAP/TERMINAL_GAP/LOSS have no locus pair to score.
PAIRS="$S_OUT/$SAMPLE.hic_pairs.tsv"
awk -F'\t' -v all="${ALL:-}" 'NR==1 {
        for (i = 1; i <= NF; i++) h[$i] = i; print; next }
     $h["type"] == "GAP" || $h["type"] == "TERMINAL_GAP" || $h["type"] == "LOSS" { next }
     all != "" || $h["review"] == "YES" { print }' "$EVENTS" > "$PAIRS"
n=$(( $(wc -l < "$PAIRS") - 1 ))
if ! "$PY" -c 'import cooler' 2>/dev/null && ! "$PY" -c 'import hicmatrix' 2>/dev/null; then
    echo "ERROR: $PY has neither cooler nor hicmatrix." >&2
    echo "       Set HIC_CONDA_ENV=<env with hicexplorer> in 00_config.sh," >&2
    echo "       or PY_BIN=<that env>/bin/python3." >&2
    exit 1
fi

echo "pairs to test: $n$([[ -n "${ALL:-}" ]] && echo ' (all events)' || echo ' (flagged for review)')"
if (( n <= 0 )); then
    echo "nothing flagged; run with ALL=1 to test every event"
    : > "$S_OUT/$SAMPLE.hic_contacts.tsv"
    exit 0
fi
echo

set -x
"$PY" "$HELPERS/hic_contact.py" "$MATRIX" \
    --pairs "$PAIRS" \
    --window "$WINDOW" \
    --samples "$SAMPLES_N" \
    --min-enrichment "$MIN_ENRICH" \
    --out "$S_OUT/$SAMPLE.hic_contacts.tsv"
set +x

# --- contact maps around each pair ---------------------------------------
if [[ "$PLOT" == "1" ]] && command -v hicPlotMatrix >/dev/null 2>&1; then
    echo
    echo "--- plotting ---"
    while IFS=$'\t' read -r eid etype ca pa cb pb rest; do
        [[ "$eid" == "event_id" || -z "$eid" ]] && continue
        png="$S_OUT/$SAMPLE.hic/$eid.png"
        [[ -s "$png" && -z "${FORCE:-}" ]] && continue
        lo_a=$(( pa - WINDOW * 5 )); (( lo_a < 1 )) && lo_a=1
        hi_a=$(( pa + WINDOW * 5 ))
        lo_b=$(( pb - WINDOW * 5 )); (( lo_b < 1 )) && lo_b=1
        hi_b=$(( pb + WINDOW * 5 ))
        err="$S_OUT/$SAMPLE.hic/$eid.plot.err"
        if hicPlotMatrix -m "$MATRIX" --outFileName "$png" \
                --region "$ca:$lo_a-$hi_a" --region2 "$cb:$lo_b-$hi_b" \
                --log1p --title "$eid $etype" >"$err" 2>&1; then
            echo "  $eid -> $png"
            rm -f "$err"
        else
            # Show the reason rather than guessing at it.
            echo "  $eid: hicPlotMatrix failed:" >&2
            grep -viE '^\s*$|warning|futurewarning|deprecat' "$err" \
                | tail -3 | sed 's/^/      /' >&2
            echo "      region was $ca:$lo_a-$hi_a / $cb:$lo_b-$hi_b" >&2
            echo "      full output: $err" >&2
        fi
    done < "$S_OUT/$SAMPLE.hic_contacts.tsv"
elif [[ "$PLOT" == "1" ]]; then
    echo
    echo "hicPlotMatrix not on PATH; skipping the PNGs. The enrichment table"
    echo "is the quantitative result and does not need it."
fi

echo
echo "done: $SAMPLE"