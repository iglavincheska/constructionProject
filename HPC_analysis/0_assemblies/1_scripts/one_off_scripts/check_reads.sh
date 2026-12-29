#!/bin/bash
# =============================================================================
# 00 - Are the read files intact?
#
#   Tests every merged (and decontaminated) fastq.gz for each sample:
#     1. gzip -t            - is the compressed stream complete?
#     2. line count % 4     - does it end on a whole record?
#   and prints, at the end, the ONLY= list of sample indices to re-run.
#
#   Use this before re-merging anything. A truncated BAM does NOT imply a
#   truncated fastq: if the mapping step was OOM-killed, samtools died
#   mid-stream and minimap2's last SAM record was cut off, which surfaces as
#   "SEQ and QUAL are of different length" even though the input was fine.
#
#   Reading every fastq is I/O-heavy but single-threaded and cheap on CPU.
#
# Usage:
#   bash 00_check_reads.sh                  # all samples
#   ONLY=3,5 bash 00_check_reads.sh         # those sample indices only
#   sbatch --time=01:00:00 --mem-per-cpu=2G --cpus-per-task=1 \
#          --output=.../logs/00_check_%j.log 00_check_reads.sh
# =============================================================================
set -uo pipefail          # NOT -e: a failing check must be reported, not fatal

_self_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
case "$_self_dir" in /var/spool/*|/tmp/slurmd*) _self_dir="" ;; esac
SCRIPTS="${SCRIPTS:-${_self_dir:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts}}"
source "$SCRIPTS/00_config.sh"

READ_DIR="${READ_DIR:-$WORK/01_reads}"
# Set FAST=1 to test only the gzip stream and skip the record-count pass. Catches
# truncation (which is what an interrupted write looks like) at roughly half the I/O.
FAST="${FAST:-}"

# all_indices returns an sbatch-style range ("1-9"), not a comma list, so
# ranges have to be expanded before anything is looked up per index.
expand_idx() {
    tr , '\n' <<<"$1" | while read -r f; do
        [[ -z "$f" ]] && continue
        if [[ "$f" == *-* ]]; then seq "${f%%-*}" "${f##*-}"; else echo "$f"; fi
    done | sort -n -u
}
indices=$(expand_idx "${ONLY:-$(all_indices)}" | paste -sd' ' -)
[[ -n "$indices" ]] || { echo "ERROR: no sample indices from ${ONLY:+ONLY=$ONLY}${ONLY:-all_indices}" >&2; exit 1; }
dc_idx=" $(expand_idx "$(decontam_indices)" | paste -sd' ' -) "

printf '%-28s %-10s %-12s %-10s %s\n' SAMPLE FILE GZIP RECORDS VERDICT
bad=""
n_checked=0
n_missing=0

check_one() {   # path -> echoes "gzip records verdict", 0 if clean
    local f="$1" g="-" r="-" v
    if [[ ! -s "$f" ]]; then
        echo "missing - MISSING"; return 1   # fields must stay space-free
    fi
    if gzip -t "$f" 2>/dev/null; then g="ok"; else g="TRUNCATED"; fi
    if [[ -z "$FAST" ]]; then
        local n; n=$(zcat -f "$f" 2>/dev/null | wc -l)
        # no spaces in this field: it is parsed back with `read -r g r v`
        if (( n % 4 == 0 )) && (( n > 0 )); then r="ok($((n / 4)))"; else r="BAD(${n}lines)"; fi
    fi
    if [[ "$g" == ok && "$r" != BAD* ]]; then v=CLEAN; else v=REDO; fi
    echo "$g $r $v"
    [[ "$v" == CLEAN ]]
}

for i in $indices; do
    [[ -n "$i" ]] || continue
    sample=$(sample_field "$i" 1)
    # Fatal, not a warning: carrying on would end in a "clean" verdict for
    # files that were never opened.
    [[ -n "$sample" ]] || { echo "ERROR: no sample at index $i in samples.tsv" >&2; exit 1; }
    sample_bad=""
    # The merged file always; the decontaminated one only where it should exist.
    for f in "$READ_DIR/$sample.ccs.merged.fastq.gz" "$READ_DIR/$sample.decontam.fastq.gz"; do
        label=$([[ "$f" == *decontam* ]] && echo decontam || echo merged)
        if [[ "$label" == decontam && ! -e "$f" ]]; then
            # absent is only a problem if this sample is meant to be decontaminated
            [[ "$dc_idx" == *" $i "* ]] || continue
        fi
        read -r g r v <<< "$(check_one "$f")"
        printf '%-28s %-10s %-12s %-10s %s\n' "$sample" "$label" "$g" "$r" "$v"
        n_checked=$((n_checked + 1))
        [[ "$g" == missing ]] && n_missing=$((n_missing + 1))
        [[ "$v" == CLEAN ]] || sample_bad=1
    done
    [[ -z "$sample_bad" ]] || bad+="${bad:+,}$i"
done

echo
if (( n_checked == 0 )); then
    echo "ERROR: no read files were tested, so this says nothing about them."
    echo "  looked under: $READ_DIR"
    echo "  for samples : $indices"
    echo "  expected    : <sample>.ccs.merged.fastq.gz"
    exit 1
fi
echo "$n_checked file(s) tested."
if (( n_missing == n_checked )); then
    echo
    echo "ERROR: every expected file is absent, so this is a path problem rather"
    echo "       than damaged reads. Nothing here needs re-merging yet."
    echo "  looked under: $READ_DIR"
    echo "  expected    : <sample>.ccs.merged.fastq.gz"
    exit 1
fi
if [[ -z "$bad" ]]; then
    echo "All read files intact. The mapping failure was not caused by the reads"
    echo "- check the job log for an oom_kill line and re-run the mapping only:"
    echo "    bash run_all.sh check"
else
    echo "Damaged or missing reads for sample indices: $bad"
    echo "Re-run the read steps for just those:"
    echo "    ONLY=$bad bash $SCRIPTS/run_all.sh reads"
fi