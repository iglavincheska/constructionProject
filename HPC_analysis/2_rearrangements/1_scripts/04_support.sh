#!/usr/bin/env bash
#
# 04_support.sh - read support for every breakpoint from 02_breakpoints.sh.
#
# For each coordinate in <sample>.bp.tsv:
#   space=self    -> the sample's reads mapped to the sample's own assembly.
#                    Reads spanning the junction say the new arrangement is
#                    really in the DNA and not an assembly join.
#   space=parent  -> the parent's reads mapped to the parent's assembly.
#                    Reads spanning continuously say the locus was intact
#                    before, so the event is novel; a drop says the parent
#                    had the same junction, so it is inherited.
#
#   bash 04_support.sh --todo
#   bash 04_support.sh
#   ONLY=IPO323_WT_18C_R3_SC2 bash 04_support.sh
#   FORCE=1 bash 04_support.sh
#
# Produces $OUT_DIR/<sample>/<sample>.support.tsv  (bp.tsv + read counts)
#      and $OUT_DIR/<sample>/<sample>.events.support.tsv  (events + verdict)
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
SPAN_AWK="${SPAN_AWK:-$HELPERS/span_reads.awk}"

# BAM_DIR holds <sample>.bam: the sample's reads mapped to its OWN assembly.
# That is what 18_check_final.sh produced, so point this at its output.
BAM_DIR="${BAM_DIR:-}"
BAM_SUFFIX="${BAM_SUFFIX:-.bam}"

MIN_FLANK="${MIN_FLANK:-500}"   # bp a read must cover either side to count
FLANK_FLOOR="${FLANK_FLOOR:-100}"  # below this the position is untestable
MIN_MAPQ="${MIN_MAPQ:-1}"       # MAPQ 0 counted separately, not here
THREADS="${THREADS:-4}"
TIME="${TIME:-4:00:00}"
MEM_PER_CPU="${MEM_PER_CPU:-4G}"

miss=()
for v in SAMPLES OUT_DIR BAM_DIR; do [[ -n "${!v}" ]] || miss+=("$v"); done
if (( ${#miss[@]} )); then
    echo "ERROR: could not resolve: ${miss[*]}" >&2
    case " ${miss[*]} " in
      *" BAM_DIR "*) echo "  set BAM_DIR=<dir with <sample>$BAM_SUFFIX, reads vs own assembly>" >&2 ;;
    esac
    case " ${miss[*]} " in
      *" OUT_DIR "*) echo "  set REARR_OUT=<the 02_breakpoints.sh output dir>" >&2 ;;
    esac
    exit 1
fi
[[ -f "$SPAN_AWK" ]] || { echo "ERROR: not found: $SPAN_AWK" >&2; exit 1; }
[[ -s "$SAMPLES" ]] || {
    echo "ERROR: samples table not found or empty: $SAMPLES" >&2
    echo "       set REARR_SAMPLE_TABLE=<path> in 00_config.sh" >&2
    exit 1; }
mkdir -p "$LOG_DIR"

samples() { awk 'NF && $1 !~ /^#/ {print $1}' "$SAMPLES"; }
bam_of()  { printf '%s' "$BAM_DIR/$1$BAM_SUFFIX"; }

ready() {
    local s="$1"
    [[ -s "$OUT_DIR/$s/$s.bp.tsv" ]] || return 1
    [[ -s "$(bam_of "$s")" ]] || return 1
}

row_done() { [[ -s "$OUT_DIR/$1/$1.support.tsv" ]]; }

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
        if ! ready "$s"; then
            r=""
            [[ -s "$OUT_DIR/$s/$s.bp.tsv" ]] || r="no breakpoints (run 02 first)"
            [[ -s "$(bam_of "$s")" ]] || r="${r:+$r; }no BAM at $(bam_of "$s")"
            echo "  not ready: $s ($r)"
        fi
    done
    echo "Tasks: ${#TODO[@]}"
    (( ${#TODO[@]} )) || { echo "nothing to do"; exit 0; }
    for s in "${TODO[@]}"; do printf '  %s\n' "$s"; done
    LIST="$OUT_DIR/.support.$(date +%s).txt"
    printf '%s\n' "${TODO[@]}" > "$LIST"
    if [[ -n "${DRY:-}" ]]; then
        echo "DRY set: nothing submitted. Task list at $LIST"; exit 0
    fi
    jid=$(sbatch --parsable --job-name=rearr_support \
        --array="1-${#TODO[@]}" \
        --time="$TIME" --cpus-per-task="$THREADS" --mem-per-cpu="$MEM_PER_CPU" \
        --output="$LOG_DIR/support_%A_%a.log" \
        --export=ALL,TODO_LIST="$LIST",REARR_SCRIPTS="$HERE" \
        "$HERE/$(basename "${BASH_SOURCE[0]}")")
    echo "submitted: $jid"
    echo "logs: $LOG_DIR/support_${jid}_*.log"
    exit 0
fi

# ---------------------------------------------------------------- task
LIST="${TODO_LIST:?TODO_LIST not set}"
SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[[ -n "$SAMPLE" ]] || { echo "ERROR: no task at index $SLURM_ARRAY_TASK_ID" >&2; exit 1; }

S_OUT="$OUT_DIR/$SAMPLE"
BP="$S_OUT/$SAMPLE.bp.tsv"
EVENTS="$S_OUT/$SAMPLE.events.tsv"
SELF_BAM=$(bam_of "$SAMPLE")

# The parent coordinates are tested in the PARENT's BAM, so find which parent
# 02_breakpoints.sh used. Its log line is authoritative; fall back to the
# samples table.
PARENT=$(awk -F'\t' 'NR>1 && $4=="parent" {print; exit}' "$BP" >/dev/null 2>&1; \
         awk -F'\t' -v s="$SAMPLE" '/^#/ && !d {for(i=1;i<=NF;i++){h=$i;
             sub(/^#[ \t]*/,"",h); gsub(/^[ \t]+|[ \t]+$/,"",h);
             if(h=="parent"||h=="parent_sample"){c=i;d=1}}}
             !/^#/ && $1==s && c {print $c; exit}' "$SAMPLES")
[[ -n "$PARENT" && "$PARENT" != "-" && "$PARENT" != "NA" ]] || PARENT=""
if [[ -z "$PARENT" && "$SAMPLE" != *_parent ]]; then
    strain="${SAMPLE%%_*}"
    genotype=$(printf '%s' "$SAMPLE" | awk -F'_' '{print $2}')
    for cand in "${strain}_${genotype}_parent" "${strain}_WT_parent"; do
        if [[ -s "$(bam_of "$cand")" ]]; then PARENT="$cand"; break; fi
    done
fi
PARENT_BAM=""
[[ -n "$PARENT" ]] && PARENT_BAM=$(bam_of "$PARENT")

echo "=============================================================="
echo " $SAMPLE   (array task ${SLURM_ARRAY_TASK_ID})"
echo "=============================================================="
echo "  breakpoints : $BP  ($(( $(wc -l < "$BP") - 1 )) coordinates)"
echo "  self BAM    : $SELF_BAM"
if [[ -n "$PARENT_BAM" && -s "$PARENT_BAM" ]]; then
    echo "  parent BAM  : $PARENT_BAM  ($PARENT)"
else
    echo "  parent BAM  : none - 'parent' rows will be reported as NA, so"
    echo "                novel/inherited cannot be settled from reads"
    PARENT_BAM=""
fi
echo "  flank       : ${MIN_FLANK} bp either side, MAPQ >= ${MIN_MAPQ}"
echo

load_tools

command -v samtools >/dev/null || { echo "ERROR: samtools not on PATH" >&2; exit 1; }

# Sequence lengths from each BAM header. A breakpoint closer to a sequence end
# than the flank can never be spanned, so the flank is reduced there and the
# position is reported as untestable rather than as zero support - otherwise
# every translocation into a chromosome end looks unsupported.
declare -A SEQLEN
load_lengths() {   # bam prefix
    local bam="$1" pre="$2" name len
    while IFS=$'\t' read -r _ name len; do
        name="${name#SN:}"; len="${len#LN:}"
        [[ -n "$name" && -n "$len" ]] && SEQLEN["$pre/$name"]="$len"
    done < <(samtools view -H "$bam" 2>/dev/null | awk -F'\t' '$1=="@SQ"')
}
load_lengths "$SELF_BAM" self
[[ -n "$PARENT_BAM" ]] && load_lengths "$PARENT_BAM" parent
echo "  sequences   : ${#SEQLEN[@]} from the BAM header(s)"
echo

# span_reads.awk counts records covering a position with >= f bp either side.
# It reports MAPQ 0 separately, which matters inside duplications where most
# reads are ambiguous.
count_span() {   # bam seq pos space -> "total mapq_ok mapq0 flank_used"
    local bam="$1" seq="$2" pos="$3" space="$4" lo hi flank len room
    flank="$MIN_FLANK"
    len="${SEQLEN[$space/$seq]:-}"
    # shrink the flank to what the sequence actually allows either side
    room=$(( pos - 1 ))
    (( room < flank )) && flank="$room"
    if [[ -n "$len" ]]; then
        room=$(( len - pos ))
        (( room < flank )) && flank="$room"
    fi
    if (( flank < FLANK_FLOOR )); then
        echo "NA NA NA terminal"; return
    fi
    lo=$(( pos - flank * 3 )); (( lo < 1 )) && lo=1
    hi=$(( pos + flank * 3 ))
    local res
    res=$(samtools view "$bam" "$seq:$lo-$hi" 2>/dev/null \
        | awk -v p="$pos" -v f="$flank" -v minmq="$MIN_MAPQ" -v tsv=1 \
              -f "$SPAN_AWK" 2>/dev/null) || res=""
    [[ -n "$res" ]] || res="0 0 0"
    echo "$res $flank"
}

SUP="$S_OUT/$SAMPLE.support.tsv"
{
    head -1 "$BP" | tr -d '\n'
    printf '\treads_total\treads_mapq_ok\treads_mapq0\tflank_used\tbam\n'
} > "$SUP.tmp"

n=0
while IFS=$'\t' read -r eid samp etype space seq pos role; do
    [[ "$eid" == "event_id" ]] && continue
    [[ -z "$eid" ]] && continue
    bam="$SELF_BAM"; label="self"
    if [[ "$space" == parent ]]; then
        if [[ -z "$PARENT_BAM" ]]; then
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\tNA\tNA\tNA\t-\t-\n' \
                "$eid" "$samp" "$etype" "$space" "$seq" "$pos" "$role" >> "$SUP.tmp"
            continue
        fi
        bam="$PARENT_BAM"; label="parent"
    fi
    read -r tot ok zero fl < <(count_span "$bam" "$seq" "$pos" "$space")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$eid" "$samp" "$etype" "$space" "$seq" "$pos" "$role" \
        "${tot:-0}" "${ok:-0}" "${zero:-0}" "${fl:-$MIN_FLANK}" "$label" >> "$SUP.tmp"
    n=$(( n + 1 ))
done < "$BP"
mv "$SUP.tmp" "$SUP"
echo "tested $n coordinate(s) -> $SUP"
echo

# ---- fold the counts back onto the events --------------------------------
# self  : the MINIMUM across that event's junctions, because an inversion is
#         only supported if BOTH ends are. One good end and one bad end is an
#         assembly join, not an inversion.
# parent: the MINIMUM across its sides, for the same reason.
OUTEV="$S_OUT/$SAMPLE.events.support.tsv"
"$PY_BIN" - "$EVENTS" "$SUP" "$OUTEV" <<'PY'
import sys

ev_path, sup_path, out_path = sys.argv[1:4]

self_min, parent_min, parent_na = {}, {}, set()
with open(sup_path) as fh:
    hdr = fh.readline().rstrip('\n').split('\t')
    ix = {k: i for i, k in enumerate(hdr)}
    for line in fh:
        f = line.rstrip('\n').split('\t')
        if len(f) < len(hdr):
            continue
        eid, space, ok = f[ix['event_id']], f[ix['space']], f[ix['reads_mapq_ok']]
        if ok == 'NA':
            if space == 'parent':
                parent_na.add(eid)
            continue
        try:
            v = int(ok)
        except ValueError:
            continue
        d = self_min if space == 'self' else parent_min
        d[eid] = v if eid not in d else min(d[eid], v)

with open(ev_path) as fh, open(out_path, 'w') as out:
    hdr = fh.readline().rstrip('\n').split('\t')
    ix = {k: i for i, k in enumerate(hdr)}
    out.write('\t'.join(hdr + ['reads_self', 'reads_parent', 'verdict']) + '\n')
    counts = {}
    for line in fh:
        f = line.rstrip('\n').split('\t')
        if len(f) < len(hdr):
            continue
        eid = f[ix['event_id']]
        etype = f[ix['type']]
        s = self_min.get(eid)
        p = parent_min.get(eid)
        if etype in ('GAP', 'TERMINAL_GAP', 'LOSS'):
            verdict = 'no_junction'       # nothing to span; judge by depth
        elif s is None:
            verdict = 'untested'
        elif s == 0:
            verdict = 'unsupported'       # no read crosses it: assembly join
        elif eid in parent_na or p is None:
            verdict = 'supported'         # real, but novel vs inherited unknown
        elif p == 0:
            verdict = 'supported_inherited'   # parent broken here too
        else:
            verdict = 'supported_novel'       # parent continuous, sample is not
        counts[verdict] = counts.get(verdict, 0) + 1
        out.write('\t'.join(f + [
            '-' if s is None else str(s),
            'NA' if eid in parent_na else ('-' if p is None else str(p)),
            verdict]) + '\n')

print('verdicts: ' + ', '.join(f'{k} {v}' for k, v in sorted(counts.items())))
print(f'  -> {out_path}')
PY

echo
echo "for manual review (>= flagged size, supported, novel):"
awk -F'\t' 'NR==1 {for(i=1;i<=NF;i++) h[$i]=i; next}
     $h["review"]=="YES" && $h["verdict"] ~ /^supported/ {
        printf "  %-16s %-14s %10s bp  %s:%s / %s:%s  self=%s parent=%s %s\n",
          $h["event_id"], $h["type"], $h["size"], $h["chrom_a"], $h["pos_a"],
          $h["chrom_b"], $h["pos_b"], $h["reads_self"], $h["reads_parent"],
          $h["verdict"] }' "$OUTEV" || true

echo
echo "done: $SAMPLE"