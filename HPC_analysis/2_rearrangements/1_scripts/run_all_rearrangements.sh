#!/usr/bin/env bash
#
# run_all.sh - 2_rearrangements, end to end.
#
#   01 pafs -> 02 breakpoints -> 03 depth -> 04 support -> 05 hic
#
# The pipeline's code is self-contained (HELPERS is local), but its inputs
# come from elsewhere: assemblies and BAMs from 0_assemblies, the sample table
# and Hi-C matrices from 1_hic. Every one of those is a 00_config.sh variable,
# so the pipeline is portable - you point the variables somewhere else.
#
# This wrapper checks all of them up front and refuses to submit anything if
# something is missing, rather than queueing five steps that each die on a
# missing file.
#
#   bash run_all.sh --check      # report what is present and what is not
#   bash run_all.sh              # preflight, then submit the chain
#   REMAP=1 bash run_all.sh      # map any missing reference BAMs first
#   ONLY=IPO323_WT_18C_R3_SC2 bash run_all.sh
#   DRY=1 bash run_all.sh        # print what would be submitted, submit nothing
#   SKIP_MAP_CHECK=1 bash run_all.sh   # proceed without the reference BAMs
#
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$HERE/00_config.sh"

STEPS=(01_pafs.sh 02_breakpoints.sh 03_depth.sh 04_support.sh 05_hic.sh)

samples() { awk 'NF && $1 !~ /^#/ {print $1}' "$REARR_SAMPLE_TABLE"; }

ref_for() {
    case "$1" in
        IR0126B*) echo "$REF_DIR/IR0126B_wchr22_+mt.fa" ;;
        *)        echo "$REF_DIR/IPO323.fa" ;;
    esac
}

asm_for()     { echo "$ASM_DIR/$1.final.fa"; }
self_bam_for(){ echo "$BAM_DIR/$1$BAM_SUFFIX"; }

# Reference-frame BAM, named after the reference it was mapped to.
ref_bam_for() {
    local s="$1" r; r=$(basename "$(ref_for "$s")" .fa)
    local c
    for c in "$REF_BAM_DIR/$s.vsREF_$r.bam" \
             "$REF_BAM_DIR/${s}_vsREF_$r.bam" \
             "$REF_BAM_DIR/$s.vs_$r.bam"; do
        [[ -s "$c" ]] && { echo "$c"; return 0; }
    done
    echo "$REF_BAM_DIR/$s.vsREF_$r.bam"   # the expected name, for the report
    return 1
}

# Hi-C matrix, via the patterns the config already defines.
hic_for() {
    local s="$1" pat p
    for pat in $HIC_MATRIX_PATTERNS; do
        # shellcheck disable=SC2059
        p=$(printf "$pat" "$s" "$s")
        [[ -s "$HIC_PARENT_MATRIX_DIR/$p" ]] && { echo "$HIC_PARENT_MATRIX_DIR/$p"; return 0; }
    done
    return 1
}

mark() { [[ -s "$1" ]] && printf 'ok   ' || printf 'MISS '; }

# ------------------------------------------------------------------ preflight
missing_required=0 missing_refbam=0 missing_hic=0

preflight() {
    echo "sample table : $REARR_SAMPLE_TABLE"
    echo "assemblies   : $ASM_DIR"
    echo "references   : $REF_DIR"
    echo "self BAMs    : $BAM_DIR"
    echo "ref BAMs     : $REF_BAM_DIR"
    echo "hi-c         : $HIC_PARENT_MATRIX_DIR"
    echo "results      : $RESULTS_DIR"
    echo "helpers      : $HELPERS"
    echo

    [[ -s "$REARR_SAMPLE_TABLE" ]] || {
        echo "ERROR: no sample table at $REARR_SAMPLE_TABLE" >&2; exit 1; }

    # The helpers this pipeline calls, by name, so a missing one is caught here
    # rather than in step 3 of 5.
    local h
    for h in call_rearrangements.py coverage_bins.py chrom_depth.py \
             n_regions.py classify_dups.py span_reads.awk hic_contact.py; do
        [[ -s "$HELPERS/$h" ]] || { echo "ERROR: helper missing: $HELPERS/$h" >&2
                                    missing_required=$(( missing_required + 1 )); }
    done
    (( missing_required == 0 )) || echo

    printf '%-28s %-5s %-5s %-5s %-5s %-5s\n' SAMPLE ASM REF SELF REFBAM HIC
    printf '%-28s %-5s %-5s %-5s %-5s %-5s\n' ---------------------------- ----- ----- ----- ------ -----

    local s a r sb rb hc
    for s in $(samples); do
        [[ -n "${ONLY:-}" && "$s" != "${ONLY}" ]] && continue
        a=$(asm_for "$s"); r=$(ref_for "$s"); sb=$(self_bam_for "$s")
        rb=$(ref_bam_for "$s") || true
        hc=$(hic_for "$s" 2>/dev/null) || hc=""

        printf '%-28s ' "$s"
        printf '%s' "$(mark "$a")"
        printf '%s' "$(mark "$r")"
        printf '%s' "$(mark "$sb")"
        printf '%s' "$(mark "$rb")"
        [[ -n "$hc" ]] && printf 'ok   \n' || printf 'MISS \n'

        [[ -s "$a"  ]] || missing_required=$(( missing_required + 1 ))
        [[ -s "$r"  ]] || missing_required=$(( missing_required + 1 ))
        [[ -s "$sb" ]] || missing_required=$(( missing_required + 1 ))
        [[ -s "$rb" ]] || missing_refbam=$(( missing_refbam + 1 ))
        [[ -n "$hc" ]] || missing_hic=$(( missing_hic + 1 ))
    done

    echo
    if (( missing_required )); then
        echo "$missing_required required input(s) missing - assemblies, references" >&2
        echo "or self-mapped BAMs. Nothing can run without these." >&2
    fi
    if (( missing_refbam )); then
        echo "$missing_refbam reference-frame BAM(s) missing. 03_depth needs these"
        echo "for the reference-frame coverage and the duplication classes."
        echo "  -> map them here first:    REMAP=1 $0"
        echo "  -> or proceed without:     SKIP_MAP_CHECK=1 $0"
    fi
    if (( missing_hic )); then
        echo "$missing_hic Hi-C matrix/matrices missing. 05_hic will skip those samples."
    fi
}

preflight
[[ "${1:-}" == "--check" ]] && exit 0

(( missing_required == 0 )) || { echo "nothing submitted." >&2; exit 1; }
if (( missing_refbam )) && [[ -z "${SKIP_MAP_CHECK:-}${REMAP:-}" ]]; then
    echo "nothing submitted; see above." >&2; exit 1
fi

# ---------------------------------------------------------------- submit ----
# Each step owns its own array: it reads its --todo list, sizes the array from
# it and submits itself. So this chains them rather than sbatch-ing them, by
# passing DEP, and reads back the job id each one prints.
#
# This needs one line in each step's sbatch call:
#     ${DEP:+--dependency=afterok:$DEP} \
# 00_map.sh already has it.
mkdir -p "$RESULTS_DIR" "${LOGS:-$RESULTS_DIR/logs}"
LOGDIR="${LOGS:-$RESULTS_DIR/logs}"

run_step() {   # script, dependency -> job id on stdout, log to stderr
    local script=$1 dep=$2 out jid
    if [[ -n "${DRY:-}" ]]; then
        echo "  DRY=1 ONLY='${ONLY:-}' DEP='$dep' bash $HERE/$script" >&2
        DRY=1 ONLY="${ONLY:-}" DEP="$dep" bash "$HERE/$script" >&2 || true
        echo "DRY"; return 0
    fi
    out=$(ONLY="${ONLY:-}" DEP="$dep" bash "$HERE/$script")
    printf '%s\n' "$out" >&2
    # "nothing to do" is success with no job: pass the previous dep through so
    # the chain is not broken by an already-finished step.
    jid=$(printf '%s\n' "$out" | grep -oE 'submitted: [0-9]+' | tail -1 | grep -oE '[0-9]+')
    if [[ -z "$jid" ]]; then echo "$dep"; else echo "$jid"; fi
}

# Remap first when asked for, so 03_depth has its reference BAMs.
dep=""
if (( missing_refbam )) && [[ -n "${REMAP:-}" ]]; then
    echo "== 00_map (producing $missing_refbam missing reference BAM(s)) =="
    dep=$(run_step 00_map.sh "$dep")
    echo
fi

for step in "${STEPS[@]}"; do
    [[ -s "$HERE/$step" ]] || { echo "ERROR: no $HERE/$step" >&2; exit 1; }
    echo "== $step =="
    dep=$(run_step "$step" "$dep")
    echo
done

echo "watch: squeue -u $USER"
echo "logs:  $LOGDIR"