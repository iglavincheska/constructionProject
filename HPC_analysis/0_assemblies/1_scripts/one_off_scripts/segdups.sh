#!/usr/bin/env bash
#
# 15_segdups.sh - call segmental duplications from alignment structure.
#
# Replaces the depth-flag-derived duplication annotation, which splits every
# resolved tandem duplication into two calls separated by a spurious "linker".
# The linker is the window around the junction where reads regain unique
# mappability (a read spanning copy A into copy B is unique in the genome),
# so it is the middle of one duplication, not a gap between two.
#
# Runs on the login node; a few minutes per sample.
#
#   bash 15_segdups.sh --todo
#   bash 15_segdups.sh
#   ONLY=IPO323_WT_18C_R3_SC2 bash 15_segdups.sh
#   FORCE=1 bash 15_segdups.sh
#
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$HERE/00_config.sh"
SCRIPTS="${SCRIPTS:-${_self_dir:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts}}"
source "$SCRIPTS/00_config.sh"
source $GDC_STACK

module load minimap2 samtools

HELPER="$HERE/helpers/call_segdups.py"
SAMPLES="${SAMPLES:-$BASE/0_assemblies/1_scripts/samples_asm.tsv}"
ASM_DIR="${ASM_DIR:-$BASE/0_assemblies/0_data/yahs_scaffolds}"
REF_DIR=$BASE/0_assemblies/0_data/references
FLAG_DIR="${FLAG_DIR:-$WORK/05_flags}"
OUT_DIR="${OUT_DIR:-$WORK/08_segdups}"
MIN_DUP="${MIN_DUP:-1000}"
THREADS="${THREADS:-8}"

mkdir -p "$OUT_DIR"

samples() {
    awk 'NF && $1 !~ /^#/ {print $1}' "$SAMPLES"
}

ref_for() {   # sample -> reference fasta
    case "$1" in
        IR0126B*) echo "$REF_DIR/IR0126B_wchr22_+mt.fa" ;;
        *)        echo "$REF_DIR/IPO323.fa" ;;
    esac
}

row_done() {  # sample
    local s="$1"
    [[ -s "$OUT_DIR/$s.segdups.tsv" ]]
}

# --todo must work without the analysis environment, and a failure here must
# never read as "nothing to do" - run_all.sh's todo_of() depends on the exit
# status, so bail loudly rather than printing an empty list.
if [[ "${1:-}" == "--todo" ]]; then
    [[ -s "$SAMPLES" ]] || { echo "ERROR: sample table not found: $SAMPLES" >&2; exit 1; }
    for s in $(samples); do
        if [[ -n "${FORCE:-}" ]] || ! row_done "$s"; then echo "$s"; fi
    done
    exit 0
fi

[[ -f "$HELPER" ]] || { echo "ERROR: helper not found: $HELPER" >&2; exit 1; }
[[ -s "$SAMPLES" ]] || { echo "ERROR: sample table not found: $SAMPLES" >&2; exit 1; }
for f in minimap2 samtools; do
    command -v "$f" >/dev/null || { echo "ERROR: $f not on PATH" >&2; exit 1; }
done

failed=()
done_n=0
skip_n=0

for s in $(samples); do
    if [[ -n "${ONLY:-}" && "$s" != "${ONLY}" ]]; then continue; fi
    if [[ -z "${FORCE:-}" ]] && row_done "$s"; then
        echo "skipped: $s (segdups.tsv present)"
        skip_n=$(( skip_n + 1 ))
        continue
    fi

    ASM="$ASM_DIR/${s}_yahs_scaffolds_final.fa"
    REF="$(ref_for "$s")"
    if [[ ! -s "$ASM" ]]; then
        echo "ERROR: assembly not found: $ASM" >&2
        failed+=("$s (no assembly)")
        continue
    fi
    if [[ ! -s "$REF" ]]; then
        echo "ERROR: reference not found: $REF" >&2
        failed+=("$s (no reference)")
        continue
    fi

    echo
    echo "=============================================================="
    echo " $s"
    echo "=============================================================="
    echo "  assembly  : $(basename "$ASM")"
    echo "  reference : $(basename "$REF")"

    (
        set -euo pipefail
        PAF="$OUT_DIR/$s.asm_vs_ref.paf"
        if [[ -n "${FORCE:-}" || ! -s "$PAF" ]]; then
            # Secondaries are KEPT deliberately.  --secondary=no suppresses a
            # block that is inconsistent with a scaffold's dominant chain even
            # when its query interval overlaps nothing else, which hid a real
            # 10.8 kb displaced segment on 18C chr6.  The caller resolves the
            # extra alignments by claiming each query stretch once.
            minimap2 -cx asm5 -N 10 -p 0.1 -t "$THREADS" "$REF" "$ASM" \
                > "$PAF.tmp" 2> "$OUT_DIR/$s.minimap2.log" \
              || { echo "minimap2 failed:" >&2
                   tail -20 "$OUT_DIR/$s.minimap2.log" >&2; exit 1; }
            mv "$PAF.tmp" "$PAF"
        else
            echo "  (reusing $(basename "$PAF"))"
        fi

        # Reference-space DUP flags, for the collapsed duplications this
        # method cannot see (only one copy is assembled, so multiplicity is 1).
        # 07_coverage_flags.sh names these <sample>.vsREF_<refname>.bin1kb.flagged.bed,
        # so glob rather than assuming the reference's name.
        FLAGS="$(ls "$FLAG_DIR/${s}.vsREF_"*.bin1kb.flagged.bed 2>/dev/null | head -1)"
        DUPBED="$OUT_DIR/$s.ref_dup.bed"
        args=()
        if [[ -n "$FLAGS" && -s "$FLAGS" ]]; then
            echo "  ref flags: $(basename "$FLAGS")"
            awk -F'\t' '$4 ~ /DUP/' "$FLAGS" > "$DUPBED" || true
            if [[ -s "$DUPBED" ]]; then
                args+=(--ref-flags "$DUPBED")
            else
                echo "  NOTE: no DUP rows in $(basename "$FLAGS")" >&2
            fi
        else
            echo "  NOTE: no ref flags matching ${s}.vsREF_*.bin1kb.flagged.bed" >&2
            echo "        collapsed duplications will not be listed." >&2
        fi

        python3 "$HELPER" "$PAF" \
            --out-prefix "$OUT_DIR/$s" \
            --min-dup "$MIN_DUP" \
            ${args[@]+"${args[@]}"} | sed 's/^/  /'
    ) || { failed+=("$s"); echo "FAILED: $s" >&2; continue; }

    done_n=$(( done_n + 1 ))
done

echo
echo "--------------------------------------------------------------"
printf 'processed %d, skipped %d, failed %d\n' "$done_n" "$skip_n" "${#failed[@]}"
if (( ${#failed[@]} )); then
    printf '  failed: %s\n' "${failed[@]}" >&2
    echo "outputs in $OUT_DIR" >&2
    exit 1
fi
echo "outputs in $OUT_DIR"