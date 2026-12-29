#!/usr/bin/env bash
#
# 00_map.sh - map HiFi reads to the strain reference, inside 2_rearrangements.
#
# Only needed when 0_assemblies/2_results/04_mapping does not already hold the
# reference-frame BAMs that 03_depth wants. The command is copied verbatim
# from 0_assemblies/1_scripts/04_mapping.sh - minimap2 -ax map-hifi piped to
# samtools sort - so BAMs produced here are interchangeable with those.
# Change the parameters and they stop being comparable.
#
#   bash 00_map.sh --todo
#   bash 00_map.sh
#   ONLY=IPO323_WT_18C_R3_SC2 bash 00_map.sh
#   FORCE=1 bash 00_map.sh
#   DRY=1 bash 00_map.sh
#
# Self-submitting array, same shape as 01_pafs.sh.
#
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$HERE/00_config.sh"

# Reads, and where our own BAMs go. Neither is in 00_config.sh yet; add them
# there if you want them configurable alongside the rest.
READS_DIR="${READS_DIR:-$BASE/0_assemblies/2_results/01_reads}"
MAP_OUT="${MAP_OUT:-$RESULTS_DIR/00_mapping}"
ALN_THREADS="${ALN_THREADS:-8}"
ALN_TIME="${ALN_TIME:-12:00:00}"
ALN_MEM="${ALN_MEM:-4G}"

mkdir -p "$MAP_OUT"

samples() { awk 'NF && $1 !~ /^#/ {print $1}' "$REARR_SAMPLE_TABLE"; }

ref_for() {
    case "$1" in
        IR0126B*) echo "$REF_DIR/IR0126B_wchr22_+mt.fa" ;;
        *)        echo "$REF_DIR/IPO323.fa" ;;
    esac
}

# Same naming as 04_mapping.sh, so the preflight in run_all.sh finds these
# whichever directory REF_BAM_DIR points at.
bam_for() {
    local s="$1" r; r=$(basename "$(ref_for "$s")" .fa)
    echo "$MAP_OUT/$s.vsREF_$r.bam"
}

reads_for() {
    local s="$1" c
    for c in "$READS_DIR/$s.ccs.merged.fastq.gz" \
             "$READS_DIR/$s.ccs.fastq.gz" \
             "$READS_DIR/$s.fastq.gz"; do
        [[ -s "$c" ]] && { echo "$c"; return 0; }
    done
    return 1
}

row_done() { [[ -s "$(bam_for "$1")" && -s "$(bam_for "$1").bai" ]]; }

todo_list() {
    local s
    for s in $(samples); do
        [[ -n "${ONLY:-}" && "$s" != "${ONLY}" ]] && continue
        if [[ -n "${FORCE:-}" ]] || ! row_done "$s"; then echo "$s"; fi
    done
}

if [[ "${1:-}" == "--todo" ]]; then todo_list; exit 0; fi

# ---------------------------------------------------------------- submit ----
if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    mapfile -t TODO < <(todo_list)
    echo "samples to map: ${#TODO[@]}"
    (( ${#TODO[@]} )) || { echo "nothing to do"; exit 0; }

    # Resolve every input now, so a missing read file is an error here rather
    # than eight hours into an array task.
    rc=0
    for s in "${TODO[@]}"; do
        r=$(ref_for "$s")
        [[ -s "$r" ]] || { echo "ERROR: no reference for $s: $r" >&2; rc=1; }
        reads_for "$s" >/dev/null || {
            echo "ERROR: no reads for $s under $READS_DIR" >&2; rc=1; }
    done
    (( rc == 0 )) || { echo "nothing submitted." >&2; exit 1; }
    printf '  %s\n' "${TODO[@]}"

    LIST="$MAP_OUT/.todo.$(date +%s).txt"
    printf '%s\n' "${TODO[@]}" > "$LIST"
    if [[ -n "${DRY:-}" ]]; then
        echo "DRY set: nothing submitted. Task list at $LIST"
        exit 0
    fi
    jid=$(sbatch --parsable \
        --job-name=rearr_map \
        --array="1-${#TODO[@]}%4" \
        ${DEP:+--dependency=afterok:$DEP} \
        --cpus-per-task="$ALN_THREADS" --mem-per-cpu="$ALN_MEM" --time="$ALN_TIME" \
        --output="${LOGS:-$RESULTS_DIR/logs}/00_map_%A_%a.log" \
        --export=ALL,TODO_LIST="$LIST" \
        "$HERE/$(basename "${BASH_SOURCE[0]}")")
    echo "submitted: $jid"
    exit 0
fi

# ------------------------------------------------------------------ task ----
LIST="${TODO_LIST:?TODO_LIST not set}"
S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[[ -n "$S" ]] || { echo "ERROR: no task at index $SLURM_ARRAY_TASK_ID" >&2; exit 1; }

REF=$(ref_for "$S")
READS=$(reads_for "$S") || { echo "ERROR: no reads for $S" >&2; exit 1; }
BAM=$(bam_for "$S")
TAG=$(basename "$BAM" .bam)

export TMPDIR="${TMPDIR_SCRATCH:-/cluster/scratch/$USER/tmp}"
mkdir -p "$TMPDIR"

command -v minimap2 >/dev/null 2>&1 || gdc_modules ${ALN_MODULES:-minimap2 samtools}
minimap2 --version

T="${SLURM_CPUS_PER_TASK:-$ALN_THREADS}"

echo "=============================================================="
echo " $S"
echo "   ref   : $REF"
echo "   reads : $READS"
echo "   bam   : $BAM"
echo "=============================================================="

# Verbatim from 04_mapping.sh. Written to .tmp.bam and moved only on success,
# so an interrupted run never leaves a short BAM that looks finished.
minimap2 -ax map-hifi -t "$T" "$REF" "$READS" 2> "$MAP_OUT/${TAG}.minimap2.log" \
  | samtools sort -@ "$T" -m 2G -T "$MAP_OUT/tmp_${TAG}" -o "$BAM.tmp.bam" -

samtools index -@ "$T" "$BAM.tmp.bam"
mv "$BAM.tmp.bam"     "$BAM"
mv "$BAM.tmp.bam.bai" "$BAM.bai"

samtools flagstat -@ "$T" "$BAM" > "$MAP_OUT/${TAG}.flagstat.txt"
echo "done: $BAM"