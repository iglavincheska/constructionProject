#!/usr/bin/env bash
#
# 18_check_final.sh - did the curation introduce new problems?
#
# Every edit creates junctions that did not exist in the input assembly. A
# junction with no spanning reads is a join the data does not support - the
# failure mode that matters most, because a wrong splice looks perfectly
# clean in the FASTA.
#
# Maps the HiFi reads to the curated assembly, reads the AGP, derives every
# component boundary in object coordinates, and counts reads crossing it with
# real anchor on both sides. Also reports per-object coverage.
#
#   bash 18_check_final.sh --todo        # which samples still need checking
#   bash 18_check_final.sh               # submit an array job for those
#   ONLY=IPO323_WT_18C_R3_SC2 bash 18_check_final.sh
#   FORCE=1 bash 18_check_final.sh
#
# Submits itself; the array task does the work. Run the array task directly
# with  SLURM_ARRAY_TASK_ID=1 bash 18_check_final.sh  to debug on the login
# node (mapping will then run there - only do that with a BAM already built).
#
set -euo pipefail

# shellcheck disable=SC1091
SCRIPTS=/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts/
source $SCRIPTS/00_config.sh

SAMPLES="${SAMPLES:-$BASE/0_assemblies/1_scripts/samples_asm.tsv}"
FINAL_DIR="${FINAL_DIR:-$WORK/10_final}"
READ_DIR="${READ_DIR:-$WORK/01_reads}"
OUT_DIR="${OUT_DIR:-$WORK/11_final_check}"
LOG_DIR="${LOG_DIR:-$OUT_DIR/logs}"
SPAN_AWK="$SCRIPTS/helpers/span_reads.awk"

FLANK="${FLANK:-2000}"
MIN_FLANK="${MIN_FLANK:-400}"
THREADS="${THREADS:-4}"
SORT_T="${SORT_T:-1}"
SORT_MEM="${SORT_MEM:-1G}"
TIME="${TIME:-00:20:00}"
MEM_PER_CPU="${MEM_PER_CPU:-2G}"

mkdir -p "$OUT_DIR" "$LOG_DIR"

samples() { awk 'NF && $1 !~ /^#/ {print $1}' "$SAMPLES"; }

# A sample is checkable once it has both a curated FASTA and its AGP.
ready()    { [[ -s "$FINAL_DIR/$1.final.fa" && -s "$FINAL_DIR/$1.final.agp" ]]; }
row_done() { [[ -s "$OUT_DIR/$1.junctions.tsv" && -s "$OUT_DIR/$1.check.log" ]]; }

todo_list() {
    local s
    for s in $(samples); do
        if [[ -n "${ONLY:-}" && "$s" != "${ONLY}" ]]; then continue; fi
        ready "$s" || continue
        if [[ -n "${FORCE:-}" ]] || ! row_done "$s"; then echo "$s"; fi
    done
}

if [[ "${1:-}" == "--todo" ]]; then
    [[ -s "$SAMPLES" ]] || { echo "ERROR: sample table not found: $SAMPLES" >&2; exit 1; }
    todo_list
    exit 0
fi

# ---------------------------------------------------------------- submit
if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    [[ -s "$SAMPLES" ]] || { echo "ERROR: sample table not found: $SAMPLES" >&2; exit 1; }
    [[ -f "$SPAN_AWK" ]] || { echo "ERROR: helper not found: $SPAN_AWK" >&2; exit 1; }

    mapfile -t TODO < <(todo_list)
    if (( ${#TODO[@]} == 0 )); then
        echo "nothing to do (no sample has both final.fa and final.agp, or all are done)"
        for s in $(samples); do
            ready "$s" || echo "  not ready: $s (missing final.fa or final.agp)"
        done
        exit 0
    fi

    # The array task indexes this file, so the mapping from index to sample is
    # fixed at submit time and cannot drift if outputs appear mid-run.
    LIST="$OUT_DIR/.todo.$(date +%s).txt"
    printf '%s\n' "${TODO[@]}" > "$LIST"
    echo "submitting ${#TODO[@]} sample(s):"
    printf '  %s\n' "${TODO[@]}"

    jid=$(sbatch --parsable \
        --job-name=final_check \
        --array="1-${#TODO[@]}" \
        --time="$TIME" \
        --cpus-per-task="$THREADS" \
        --mem-per-cpu="$MEM_PER_CPU" \
        --output="$LOG_DIR/final_check_%A_%a.log" \
        --export=ALL,TODO_LIST="$LIST",FLANK="$FLANK",MIN_FLANK="$MIN_FLANK",\
THREADS="$THREADS",SORT_T="$SORT_T",SORT_MEM="$SORT_MEM" \
        "$SCRIPTS/$(basename "${BASH_SOURCE[0]}")")
    echo "submitted: $jid"
    echo "logs: $LOG_DIR/final_check_${jid}_*.log"
    exit 0
fi

# ---------------------------------------------------------------- array task
LIST="${TODO_LIST:?TODO_LIST not set - the submit step passes it}"
[[ -s "$LIST" ]] || { echo "ERROR: todo list missing: $LIST" >&2; exit 1; }
SAMPLE="$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")"
[[ -n "$SAMPLE" ]] || { echo "ERROR: no sample at index $SLURM_ARRAY_TASK_ID" >&2; exit 1; }

ASM="$FINAL_DIR/$SAMPLE.final.fa"
AGP="$FINAL_DIR/$SAMPLE.final.agp"
READS="${READS:-$READ_DIR/$SAMPLE.ccs.merged.fastq.gz}"
BAM="${BAM:-$OUT_DIR/$SAMPLE.final.bam}"
REPORT="$OUT_DIR/$SAMPLE.check.log"
JUNC="$OUT_DIR/$SAMPLE.junctions.tsv"

exec > >(tee "$REPORT") 2>&1

echo "=============================================================="
echo " $SAMPLE   (array task ${SLURM_ARRAY_TASK_ID})"
echo "=============================================================="

for f in "$ASM" "$AGP" "$SPAN_AWK"; do
    [[ -s "$f" ]] || { echo "ERROR: not found: $f" >&2; exit 1; }
done
for f in minimap2 samtools; do
    command -v "$f" >/dev/null || { echo "ERROR: $f not on PATH" >&2; exit 1; }
done
[[ -f "$ASM.fai" ]] || samtools faidx "$ASM"

if ! samtools quickcheck "$BAM" 2>/dev/null; then
    if [[ ! -s "$READS" ]]; then
        echo "ERROR: reads not found: $READS" >&2
        echo "       set READS= or READ_DIR= to the decontaminated HiFi fastq." >&2
        exit 1
    fi
    echo "mapping $(basename "$READS") -> $(basename "$ASM")"
    # -m is PER THREAD; -@ 8 -m 2G reserves 16 GB and gets OOM-killed.
    minimap2 -ax map-hifi -t "$THREADS" "$ASM" "$READS" 2> "$OUT_DIR/$SAMPLE.mm2.log" \
      | samtools sort -@ "$SORT_T" -m "$SORT_MEM" -T "$OUT_DIR/tmp_$SAMPLE" \
            -o "$BAM.tmp.bam" - \
      || { echo "mapping failed:" >&2; tail -20 "$OUT_DIR/$SAMPLE.mm2.log" >&2; exit 1; }
    mv "$BAM.tmp.bam" "$BAM"
    samtools index "$BAM"
else
    echo "reusing $(basename "$BAM")"
fi

# ---------------------------------------------------------------- junctions
awk -F'\t' -v OFS='\t' '
!/^#/ && NF >= 5 {
    if ($1 != obj) { obj = $1; prev_type = ""; prev_id = ""; prev_end = 0 }
    if (prev_type != "") print obj, prev_end, prev_type, prev_id, $5, $6;
    prev_type = $5; prev_id = $6; prev_end = $3;
}' "$AGP" > "$JUNC"

n_junc=$(wc -l < "$JUNC")
echo
echo "AGP: $(awk '!/^#/' "$AGP" | wc -l) parts, $n_junc internal boundaries"
if (( n_junc == 0 )); then
    echo "no multi-part objects - nothing was spliced, nothing to check."
    exit 0
fi

declare -A OBJLEN
while IFS=$'\t' read -r o l; do OBJLEN["$o"]="$l"; done < <(cut -f1,2 "$ASM.fai")

echo
printf '%-14s %12s  %-26s %s\n' "object" "position" "components" "spanning reads"
printf '%s\n' "---------------------------------------------------------------------------------------------"

unsupported=(); gapped=(); shrunk=()
while IFS=$'\t' read -r obj pos ltype lid rtype rid; do
    if [[ "$ltype" == "U" || "$rtype" == "U" ]]; then
        printf '%-14s %12s  %-26s %s\n' "$obj" "$pos" "${lid} | ${rid}" \
               "gap - not spannable"
        gapped+=("$obj:$pos")
        continue
    fi
    # A junction closer than FLANK to an object end can never carry the full
    # anchor and would read as unsupported whatever the data says.
    olen="${OBJLEN[$obj]:-0}"
    eff=$FLANK
    left=$(( pos - 1 )); right=$(( olen - pos ))
    if (( left  < eff )); then eff=$left;  fi
    if (( right < eff )); then eff=$right; fi
    if (( eff < MIN_FLANK )); then
        printf '%-14s %12s  %-26s %s\n' "$obj" "$pos" \
               "$(printf '%s | %s' "$lid" "$rid")" \
               "only ${eff} bp of object either side - not testable"
        shrunk+=("$obj:$pos  (anchor ${eff} bp, not testable)")
        continue
    fi
    if (( eff < FLANK )); then shrunk+=("$obj:$pos  (anchor reduced to ${eff} bp)"); fi
    lo=$(( pos - eff - 4000 ))
    if (( lo < 1 )); then lo=1; fi
    hi=$(( pos + eff + 4000 ))
    line="$(samtools view "$BAM" "${obj}:${lo}-${hi}" 2>/dev/null \
            | awk -v p="$pos" -v f="$eff" -v lab="" -f "$SPAN_AWK")"
    # span_reads.awk pads the label, so the count is the first number before
    # the word "spanning" - not a fixed field index.
    n="$(printf '%s' "$line" | grep -oE '[0-9]+ spanning' | head -1 | cut -d' ' -f1)"
    printf '%-14s %12s  %-26s %s\n' "$obj" "$pos" \
           "$(printf '%s | %s' "$lid" "$rid")" "$(printf '%s' "$line" | sed 's/^ *//')"
    if [[ -z "$n" || "$n" == "0" ]]; then
        unsupported+=("$obj:$pos  ($lid | $rid)")
    fi
done < "$JUNC"

# ---------------------------------------------------------------- coverage
echo
echo "per-object coverage (mean depth, MAPQ unfiltered):"
while read -r obj len; do
    read -r mean zero < <(samtools depth -a -Q 0 -r "$obj" "$BAM" 2>/dev/null \
        | awk '{s+=$3; n++; if ($3==0) z++}
               END {printf "%.1f %.2f\n", (n?s/n:0), (n?100*z/n:0)}')
    printf '  %-14s %12s bp   mean %8s   %%zero %6s\n' "$obj" "$len" "$mean" "$zero"
done < <(cut -f1,2 "$ASM.fai")

echo
echo "--------------------------------------------------------------"
if (( ${#gapped[@]} )); then
    printf 'gaps (expected, not spannable): %d\n' "${#gapped[@]}"
fi
if (( ${#shrunk[@]} )); then
    printf 'anchor reduced near an object end: %d\n' "${#shrunk[@]}"
    printf '  %s\n' "${shrunk[@]}"
fi
if (( ${#unsupported[@]} )); then
    echo "UNSUPPORTED JUNCTIONS: ${#unsupported[@]}"
    printf '  %s\n' "${unsupported[@]}"
    echo
    echo "A spliced junction with zero spanning reads is not supported by the"
    echo "data. Before treating it as a real problem, check for an N gap within"
    echo "the anchor distance - no read can cross Ns, which produces the same"
    echo "zero. Otherwise the splice coordinates are wrong."
    exit 1
fi
echo "all $(( n_junc - ${#gapped[@]} - ${#shrunk[@]} )) fully-anchored junctions have spanning read support"
echo "outputs in $OUT_DIR"