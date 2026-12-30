#!/usr/bin/env bash
#
# 16_orient_rename.sh - HPC driver for helpers/orient_and_rename_scaffolds.py
#
# Reuses the assembly-vs-reference PAF that 08_paf_vcf.sh already produced, so
# no realignment is needed; falls back to letting the python script run
# minimap2 itself when no PAF is found.
#
#   bash 16_orient_rename.sh --todo
#   bash 16_orient_rename.sh
#   ONLY=IPO323_WT_18C_R3_SC2 bash 16_orient_rename.sh
#   FORCE=1 MIN_LEN=50000 bash 16_orient_rename.sh
#
# Submit it instead of running inline only when the PAF is missing and
# minimap2 has to run:
#   sbatch --time=1:00:00 --mem-per-cpu=4G --cpus-per-task=8 \
#          --wrap "bash $PWD/16_orient_rename.sh"
#
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$HERE/00_config.sh"

HELPER="$HERE/helpers/orient_and_rename_scaffolds.py"
SAMPLES="${SAMPLES:-$BASE/0_assemblies/1_scripts/samples_asm.tsv}"
ASM_DIR="${ASM_DIR:-$BASE/0_assemblies/0_data/yahs_scaffolds}"
REF_DIR=$BASE/0_assemblies/0_data/references
PAF_DIR="${PAF_DIR:-$WORK/06_paf_vcf}"
OUT_DIR="${OUT_DIR:-$WORK/09_oriented}"
MIN_LEN="${MIN_LEN:-10}" #keep everything!
THREADS="${THREADS:-8}"

# mt is KEPT by default here, unlike the script's own default.  A mapping
# reference without the mitochondrion forces mt reads onto nuclear
# mt-derived paralogues, which is worse than carrying mt as a sequence.
EXCLUDE_REF="${EXCLUDE_REF:-}"

mkdir -p "$OUT_DIR"

samples() { awk 'NF && $1 !~ /^#/ {print $1}' "$SAMPLES"; }

ref_for() {
    case "$1" in
        IR0126B*) echo "$REF_DIR/IR0126B_wchr22_+mt.fa" ;;
        *)        echo "$REF_DIR/IPO323.fa" ;;
    esac
}

# The PAF written by 08_paf_vcf.sh; naming has drifted, so try the plausible
# spellings rather than hard-coding one and silently realigning.
paf_for() {
    local s="$1" c
    for c in "$PAF_DIR/$s.paf" \
             "$PAF_DIR/$s.asm_vs_ref.paf" \
             "$PAF_DIR/${s}_asm_vs_ref.paf" \
             "$WORK/08_segdups/$s.asm_vs_ref.paf"; do
        if [[ -s "$c" ]]; then echo "$c"; return 0; fi
    done
    return 1
}

row_done() { [[ -s "$OUT_DIR/$1.oriented.fa" ]]; }

if [[ "${1:-}" == "--todo" ]]; then
    [[ -s "$SAMPLES" ]] || { echo "ERROR: sample table not found: $SAMPLES" >&2; exit 1; }
    for s in $(samples); do
        if [[ -n "${FORCE:-}" ]] || ! row_done "$s"; then echo "$s"; fi
    done
    exit 0
fi

[[ -f "$HELPER" ]] || { echo "ERROR: helper not found: $HELPER" >&2; exit 1; }
[[ -s "$SAMPLES" ]] || { echo "ERROR: sample table not found: $SAMPLES" >&2; exit 1; }
command -v minimap2 >/dev/null || echo "NOTE: minimap2 not on PATH; only PAF reuse will work" >&2

# Annotation BEDs, if present.  The TE GFF carries the family in column 3,
# not in the attributes - established the hard way.
ANNOT_ARGS=()
TE_GFF="${TE_GFF:-$REF_DIR/IPO323.TE_2023.gff}"
TE_BED="$OUT_DIR/IPO323.TE_2023.bed"
if [[ -s "$TE_GFF" ]]; then
    if [[ ! -s "$TE_BED" || "$TE_GFF" -nt "$TE_BED" ]]; then
        awk -F'\t' '!/^#/ && NF >= 5 {print $1"\t"($4-1)"\t"$5"\t"$3}' "$TE_GFF" > "$TE_BED.tmp"
        mv "$TE_BED.tmp" "$TE_BED"
        echo "TE BED: $(wc -l < "$TE_BED") features -> $(basename "$TE_BED")"
    fi
    ANNOT_ARGS+=(--annot "TE=$TE_BED")
fi
for pair in "centromere=$REF_DIR/IPO323_centromeres.bed" \
            "gene=$REF_DIR/IPO323.genesOnly.bed"; do
    p="${pair#*=}"
    if [[ -s "$p" ]]; then ANNOT_ARGS+=(--annot "$pair"); fi
done

failed=(); done_n=0; skip_n=0

for s in $(samples); do
    if [[ -n "${ONLY:-}" && "$s" != "${ONLY}" ]]; then continue; fi
    if [[ -z "${FORCE:-}" ]] && row_done "$s"; then
        echo "skipped: $s (oriented.fa present)"
        skip_n=$(( skip_n + 1 )); continue
    fi

    ASM="$ASM_DIR/${s}_yahs_scaffolds_final.fa"
    REF="$(ref_for "$s")"
    if [[ ! -s "$ASM" ]]; then
        echo "ERROR: assembly not found: $ASM" >&2
        failed+=("$s (no assembly)"); continue
    fi
    if [[ ! -s "$REF" ]]; then
        echo "ERROR: reference not found: $REF" >&2
        failed+=("$s (no reference)"); continue
    fi

    echo
    echo "=============================================================="
    echo " $s"
    echo "=============================================================="

    PAF_ARGS=()
    if PAF="$(paf_for "$s")"; then
        echo "  reusing PAF: $PAF"
        if ! head -1 "$PAF" | grep -q 'cg:Z:'; then
            echo "  WARNING: that PAF has no cg:Z, so it was made without minimap2 -c" >&2
            echo "           and the identity filter will be approximate." >&2
        fi
        PAF_ARGS+=(--paf "$PAF")
    else
        echo "  no existing PAF found under $PAF_DIR - minimap2 will run"
    fi

    (
        set -euo pipefail
        python3 "$HELPER" \
            --query          "$ASM" \
            --ref            "$REF" \
            --out            "$OUT_DIR/$s.oriented.fa" \
            --dropped-tsv    "$OUT_DIR/$s.dropped_hits.tsv" \
            --dropped-fasta  "$OUT_DIR/$s.dropped.fa" \
            --excluded-fasta "$OUT_DIR/$s.excluded.fa" \
            --exclude-ref    "$EXCLUDE_REF" \
            --min-len        "$MIN_LEN" \
            --threads        "$THREADS" \
            ${PAF_ARGS[@]+"${PAF_ARGS[@]}"} \
            ${ANNOT_ARGS[@]+"${ANNOT_ARGS[@]}"} \
          2>&1 | tee "$OUT_DIR/$s.orient.log" | sed 's/^/  /'
        # tee keeps the full log; the pipe's exit status must come from python,
        # not from sed, or a crash reads as success.
        exit "${PIPESTATUS[0]}"
    ) || { failed+=("$s"); echo "FAILED: $s (see $OUT_DIR/$s.orient.log)" >&2; continue; }

    if [[ -s "$OUT_DIR/$s.oriented.fa" ]]; then
        command -v samtools >/dev/null && samtools faidx "$OUT_DIR/$s.oriented.fa"
    fi
    done_n=$(( done_n + 1 ))
done

echo
echo "--------------------------------------------------------------"
printf 'processed %d, skipped %d, failed %d\n' "$done_n" "$skip_n" "${#failed[@]}"
if (( ${#failed[@]} )); then
    printf '  failed: %s\n' "${failed[@]}" >&2
    exit 1
fi
echo "outputs in $OUT_DIR"