#!/usr/bin/env bash
#
# 13_dup_identity.sh - for each resolved (two-copy) duplication:
#
#   [1] how similar are the two assembled copies, and is any part of the
#       duplication assignable to one copy by short reads
#   [2] what holds the arrangement together - the spacer between the copies,
#       and the reads spanning each boundary - i.e. what collapsing destroys
#
# Runs on the login node; a couple of minutes per locus.
#
#   bash 13_dup_identity.sh                 # every pair in the table below
#   bash 13_dup_identity.sh chr4            # one locus
#   FLANK=5000 bash 13_dup_identity.sh      # stricter spanning-read flank
#
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$HERE/00_config.sh"
module load stack
source $GDC_STACK
module load minimap2 samtools
HELPER="$HERE/helpers/dup_identity.py"
[[ -f "$HELPER" ]] || { echo "ERROR: helper not found: $HELPER" >&2; exit 1; }

SAMPLE="${SAMPLE:-IPO323_WT_18C_R3_SC2}"
ASM="${ASM:-$BASE/0_assemblies/0_data/yahs_scaffolds/${SAMPLE}_yahs_scaffolds_final.fa}"
BAM="${BAM:-$WORK/04_mapping/${SAMPLE}.self.bam}"
OUT_DIR="${OUT_DIR:-$WORK/06_dup_identity/$SAMPLE}"
FLANK="${FLANK:-2000}"          # bp of unique anchor required either side
READ_LENGTHS="${READ_LENGTHS:-100,150,250}"

mkdir -p "$OUT_DIR"

# label  scaffold  copyA_start copyA_end  copyB_start copyB_end
# Coordinates are 1-based inclusive, as you read them off the flag tables.
# Edit this table as you confirm further loci.
PAIRS="
chr1 scaffold_1 2972000 3092000 3113000 3230000
chr4 scaffold_4  845000  960000  994000 1105000
"

want="${1:-}"

for f in minimap2 samtools; do
    command -v "$f" >/dev/null || { echo "ERROR: $f not on PATH" >&2; exit 1; }
done
[[ -s "$ASM" ]] || { echo "ERROR: assembly not found: $ASM" >&2; exit 1; }
[[ -f "$ASM.fai" ]] || samtools faidx "$ASM"

have_bam=1
if ! samtools quickcheck "$BAM" 2>/dev/null; then
    echo "NOTE: no usable BAM at $BAM - skipping the spanning-read tests." >&2
    echo "      Identity and spacer analysis will still run." >&2
    have_bam=0
fi

SPAN_AWK="$HERE/helpers/span_reads.awk"
[[ -f "$SPAN_AWK" ]] || { echo "ERROR: helper not found: $SPAN_AWK" >&2; exit 1; }

span_count() {   # scaffold pos label
    local scaf="$1" pos="$2" label="$3"
    local lo=$(( pos - FLANK )) hi=$(( pos + FLANK ))
    if (( lo < 1 )); then lo=1; fi
    samtools view "$BAM" "${scaf}:${lo}-${hi}" 2>/dev/null \
      | awk -v p="$pos" -v f="$FLANK" -v lab="$label" -f "$SPAN_AWK"
}

for label in $(printf '%s\n' "$PAIRS" | awk 'NF {print $1}'); do
    [[ -n "$want" && "$label" != "$want" ]] && continue

    read -r _ scaf a_s a_e b_s b_e < <(printf '%s\n' "$PAIRS" | awk -v l="$label" '$1 == l')

    a_len=$(( a_e - a_s + 1 ))
    b_len=$(( b_e - b_s + 1 ))
    gap=$(( b_s - a_e - 1 ))

    echo
    echo "================================================================"
    echo " $label   $scaf"
    echo "================================================================"
    printf '  copy A : %s:%s-%s   %s bp\n' "$scaf" "$(printf "%'d" $a_s)" "$(printf "%'d" $a_e)" "$(printf "%'d" $a_len)"
    printf '  copy B : %s:%s-%s   %s bp\n' "$scaf" "$(printf "%'d" $b_s)" "$(printf "%'d" $b_e)" "$(printf "%'d" $b_len)"
    if (( gap > 0 )); then
        printf '  spacer : %s bp between them (%s:%s-%s)\n' \
            "$(printf "%'d" $gap)" "$scaf" "$(printf "%'d" $((a_e+1)))" "$(printf "%'d" $((b_s-1)))"
    elif (( gap == 0 )); then
        echo "  spacer : none - the copies abut directly"
    else
        printf '  NOTE   : the two intervals overlap by %s bp; check the table\n' "$(printf "%'d" $(( -gap )))"
    fi

    A="$OUT_DIR/${label}.copyA.fa"
    B="$OUT_DIR/${label}.copyB.fa"
    samtools faidx "$ASM" "${scaf}:${a_s}-${a_e}" > "$A"
    samtools faidx "$ASM" "${scaf}:${b_s}-${b_e}" > "$B"

    echo
    echo "[1] sequence identity between the copies"
    echo "----------------------------------------------------------------"
    PAF="$OUT_DIR/${label}.pair.paf"
    # -x asm5 is deliberately strict; a pair that fails to align at asm5 is
    # not a recent duplication and the 'collapse' question does not arise.
    minimap2 -cx asm5 --cs -t 4 "$A" "$B" > "$PAF" 2> "$OUT_DIR/${label}.minimap2.log" || true
    if [[ ! -s "$PAF" ]]; then
        echo "    no alignment at asm5 - the copies have diverged past ~5%."
        echo "    They are distinct sequence; do not collapse."
        sed -n '1,5p' "$OUT_DIR/${label}.minimap2.log" | sed 's/^/    | /'
    else
        python3 "$HELPER" "$PAF" \
            --read-lengths "$READ_LENGTHS" \
            --sites "$OUT_DIR/${label}.diffs.tsv" | sed 's/^/    /'
    fi

    echo
    echo "[2] what holds the arrangement together"
    echo "----------------------------------------------------------------"
    if (( have_bam )); then
        echo "  reads spanning each boundary with >=${FLANK} bp either side:"
        span_count "$scaf" "$a_s" "left flank -> copy A"
        if (( gap > 0 )); then
            span_count "$scaf" "$a_e" "copy A -> spacer"
            span_count "$scaf" "$b_s" "spacer -> copy B"
        else
            span_count "$scaf" "$a_e" "copy A -> copy B"
        fi
        span_count "$scaf" "$b_e" "copy B -> right flank"
    else
        echo "  (skipped - no BAM)"
    fi

    echo
    echo "  what collapsing would do:"
    removed='copy B'
    if (( gap > 0 )); then removed='copy B and the spacer'; fi
    printf '    removing %s joins %s:%s directly to %s:%s,\n' \
        "$removed" \
        "$scaf" "$(printf "%'d" $a_e)" "$scaf" "$(printf "%'d" $((b_e+1)))"
    printf '    creating a junction that is absent from the genome.  The %s bp\n' \
        "$(printf "%'d" $(( b_e - a_e )))"
    echo '    it replaces currently carries the reads counted above; after'
    echo '    collapsing they soft-clip or fail to place, and any Hi-C pair'
    echo '    crossing the new seam is a false short-range contact.'
done

echo
echo "outputs in $OUT_DIR"