#!/usr/bin/env bash
#
# 14_region_origin.sh - where does each part of an unmappable region come from?
#
# Tiles a region of the assembly into windows, maps every window to the
# reference keeping secondary hits, and reports per window:
#
#   how many places in the reference it matches, where the best match is,
#   which other chromosomes it hits, and whether it is annotated TE.
#
# A window with one hit is unique sequence.  Two hits is a duplication.
# Many hits scattered across chromosomes is a repeat family, and no amount
# of assembly curation will make it mappable.
#
#   bash 14_region_origin.sh scaffold_4 845000 1105000
#   WIN=2000 bash 14_region_origin.sh scaffold_1 2972000 3230000
#   bash 14_region_origin.sh scaffold_4 960001 993999      # the spacer alone
#
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$HERE/00_config.sh"
source $GDC_STACK
module load samtools minimap2

SCAF="${1:?usage: $0 <scaffold> <start> <end>}"
START="${2:?usage: $0 <scaffold> <start> <end>}"
END="${3:?usage: $0 <scaffold> <start> <end>}"

SAMPLE="${SAMPLE:-IPO323_WT_18C_R3_SC2}"
ASM="${ASM:-$BASE/0_assemblies/0_data/yahs_scaffolds/${SAMPLE}_yahs_scaffolds_final.fa}"
REF="${REF:-$BASE/0_assemblies/0_data/references/IPO323.fa}"
TE_GFF="$BASE/0_assemblies/0_data/IPO323.TE_2023.gff"
WIN="${WIN:-1000}"
MAX_HITS="${MAX_HITS:-50}"
OUT_DIR="${OUT_DIR:-$WORK/07_region_origin/$SAMPLE}"

mkdir -p "$OUT_DIR"
TAG="${SCAF}_${START}_${END}"

for f in minimap2 samtools; do
    command -v "$f" >/dev/null || { echo "ERROR: $f not on PATH" >&2; exit 1; }
done
for f in "$ASM" "$REF"; do
    [[ -s "$f" ]] || { echo "ERROR: not found: $f" >&2; exit 1; }
    [[ -f "$f.fai" ]] || samtools faidx "$f"
done

WFA="$OUT_DIR/$TAG.windows.fa"
: > "$WFA"
n=0
pos=$START
while (( pos <= END )); do
    hi=$(( pos + WIN - 1 ))
    if (( hi > END )); then hi=$END; fi
    if (( hi - pos + 1 >= 500 )); then          # skip a runt tail
        samtools faidx "$ASM" "${SCAF}:${pos}-${hi}" \
          | sed "1s|.*|>w${pos}_${hi}|" >> "$WFA"
        n=$(( n + 1 ))
    fi
    pos=$(( hi + 1 ))
done
printf 'region %s:%s-%s  (%s bp)  tiled into %s windows of %s bp\n' \
    "$SCAF" "$(printf "%'d" "$START")" "$(printf "%'d" "$END")" \
    "$(printf "%'d" $(( END - START + 1 )))" "$n" "$(printf "%'d" "$WIN")"
echo

# Secondary hits are the whole point here, so -N is high and -p low.
# stderr is kept: a silent minimap2 failure once cost us an afternoon.
PAF="$OUT_DIR/$TAG.vs_ref.paf"
minimap2 -cx asm5 -N "$MAX_HITS" -p 0.05 -t 4 "$REF" "$WFA" \
    > "$PAF" 2> "$OUT_DIR/$TAG.minimap2.log" || {
        echo "minimap2 failed:" >&2; cat "$OUT_DIR/$TAG.minimap2.log" >&2; exit 1; }
if [[ ! -s "$PAF" ]]; then
    echo "no window matched the reference at asm5 - the region is novel sequence." >&2
    sed -n '1,10p' "$OUT_DIR/$TAG.minimap2.log" | sed 's/^/  | /' >&2
    exit 0
fi

TE_BED="$OUT_DIR/te.bed"
if [[ -s "$TE_GFF" ]]; then
    # RepeatMasker-derived GFFs vary: GFF3 Name=/Target=, GFF2
    # Target "Motif:fam" 1 5590, or a bare family in column 9.  Try each, and
    # REPORT the outcome - a parser that silently yields "-" is worse than one
    # that fails, because the TE column then looks answered.
    awk -F'\t' '
    function clean(s) {
        gsub(/^[ \t"]+|[ \t"]+$/, "", s);
        sub(/^Motif:/, "", s);
        sub(/[ \t]+[0-9]+[ \t]+[0-9]+$/, "", s);   # trailing Target coords
        gsub(/"/, "", s);
        return s;
    }
    function generic(t) {   # SO/RepeatMasker type words that are not family names
        return (t == "match" || t == "similarity" || t == "dispersed_repeat" ||
                t == "repeat_region" || t == "transposable_element" ||
                t == "transposable_element_gene" || t == "match_part" ||
                t == "region" || t == "gene" || t == "exon" || t == "CDS" ||
                t == "mRNA" || t == "." || t == "");
    }
    !/^#/ && NF >= 5 {
        total++;
        a = (NF >= 9 ? $9 : ""); fam = "";
        if      (match(a, /[Nn]ame=[^;]+/))        fam = clean(substr(a, RSTART+5, RLENGTH-5));
        else if (match(a, /Target=[^;]+/))         fam = clean(substr(a, RSTART+7, RLENGTH-7));
        else if (match(a, /Target[ \t]+"[^"]+"/))  fam = clean(substr(a, RSTART+6, RLENGTH-6));
        else if (match(a, /[Ff]amily=[^;]+/))      fam = clean(substr(a, RSTART+7, RLENGTH-7));
        else if (match(a, /[Cc]lass=[^;]+/))       fam = clean(substr(a, RSTART+6, RLENGTH-6));
        else if (match(a, /[Mm]otif:[^;" \t]+/))   fam = clean(substr(a, RSTART, RLENGTH));
        else if (a != "" && a !~ /[=;]/)           fam = clean(a);
        # RepeatMasker often writes the family as the feature type instead
        if (generic(fam) && !generic($3)) { fam = clean($3); src3++ }
        if (nex < 3) { ex[++nex] = $0 }
        if (generic(fam) || fam == "-") { unnamed++; next }
        named++;
        print $1"\t"($4-1)"\t"$5"\t"fam > "/dev/stdout";
        if (!(fam in seenfam)) { seenfam[fam] = 1; nfam++ }
    }
    END {
        printf "TE GFF: %d features, %d named (%d distinct families), %d unnamed%s\n",
               total, named, nfam, unnamed,
               (src3 ? sprintf(" [%d from column 3]", src3) : "") > "/dev/stderr";
        if (named == 0 && total > 0) {
            printf "  WARNING: no family name parsed from any feature.\n" > "/dev/stderr";
            printf "  The TE column will be blank rather than wrong. First records,\n" > "/dev/stderr";
            printf "  with tabs shown as <TAB>:\n" > "/dev/stderr";
            for (i = 1; i <= nex; i++) {
                line = ex[i]; gsub(/\t/, "<TAB>", line);
                printf "    %s\n", line > "/dev/stderr";
            }
        }
    }' "$TE_GFF" > "$TE_BED"
    if [[ ! -s "$TE_BED" ]]; then
        echo "NOTE: TE annotation unusable - the TE column will be blank." >&2
    fi
else
    echo "NOTE: no TE GFF at $TE_GFF - the TE column will be blank." >&2
    : > "$TE_BED"
fi

# Reference chromosome names must match between the GFF and the FASTA, or
# every lookup silently misses.  Check rather than assume.
if [[ -s "$TE_BED" ]]; then
    shared=$(awk 'NR==FNR {g[$1]=1; next} ($1 in g) {n++} END {print n+0}' \
                 "$TE_BED" "$REF.fai")
    if (( shared == 0 )); then
        echo "WARNING: no chromosome name in the TE GFF matches the reference FASTA." >&2
        echo "  GFF uses: $(cut -f1 "$TE_BED" | sort -u | head -3 | tr '\n' ' ')" >&2
        echo "  FASTA has: $(cut -f1 "$REF.fai" | head -3 | tr '\n' ' ')" >&2
        echo "  The TE column will be blank. Rename one to match the other." >&2
        : > "$TE_BED"
    fi
fi

printf '%-22s %5s  %-28s %6s  %s\n' \
    "window (asm)" "hits" "best hit (reference)" "ident" "also hits / TE"
printf '%s\n' "--------------------------------------------------------------------------------------"

awk -F'\t' -v OFS='\t' -v tebed="$TE_BED" '
function commify(x,   s, out) {
    s = sprintf("%d", x); out = "";
    while (length(s) > 3) { out = "," substr(s, length(s)-2) out; s = substr(s, 1, length(s)-3) }
    return s out;
}
BEGIN {
    nte = 0;
    if (tebed != "") {
        while ((getline line < tebed) > 0) {
            split(line, t, "\t");
            nte++; tc[nte] = t[1]; ts[nte] = t[2]; teo[nte] = t[3]; tf[nte] = t[4];
        }
    }
}
{
    w = $1;
    if (!(w in nhit)) { order[++no] = w }
    nhit[w]++;
    ident = $10 / $11;
    key = $6" "$8" "$9" "ident;
    if (!(w in bestid) || ident * $11 > bestscore[w]) {
        bestscore[w] = ident * $11;
        bestid[w]    = ident;
        bestchr[w]   = $6; bests[w] = $8; beste[w] = $9;
    }
    seen[w, $6] = 1;
}
END {
    for (i = 1; i <= no; i++) {
        w = order[i];
        # other chromosomes hit, excluding the best one
        others = "";
        for (k in seen) {
            split(k, p, SUBSEP);
            if (p[1] == w && p[2] != bestchr[w]) others = others (others ? "," : "") p[2];
        }
        # TE families overlapping the best hit
        fams = "";
        for (j = 1; j <= nte; j++) {
            if (tc[j] == bestchr[w] && ts[j] < beste[w] && teo[j] > bests[w]) {
                if (tf[j] != "" && tf[j] != "-" && index(fams, tf[j]) == 0)
                    fams = fams (fams ? "," : "") tf[j];
            }
        }
        extra = others;
        if (fams != "") extra = extra (extra ? "   " : "") "[TE: " fams "]";
        sub(/^w/, "", w);
        printf "%-22s %5d  %-28s %5.1f%%  %s\n",
               w, nhit[order[i]],
               bestchr[order[i]] ":" commify(bests[order[i]]) "-" commify(beste[order[i]]),
               100 * bestid[order[i]], extra;
    }
}
' "$PAF"

echo
echo "hit-count summary:"
awk -F'\t' '{n[$1]++} END {for (w in n) c[n[w]]++;
    for (k in c) printf "  %4d window(s) with %3d reference hit(s)\n", c[k], k}' "$PAF" \
  | sort -k4 -n

echo
echo "outputs in $OUT_DIR"
