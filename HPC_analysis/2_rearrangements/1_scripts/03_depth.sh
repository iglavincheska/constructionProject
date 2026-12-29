#!/usr/bin/env bash
#
# 03_depth.sh - the part a breakpoint analysis structurally cannot see.
#
# Two things leave no junction in an assembly-vs-assembly alignment:
#
#   collapsed duplications   the genome has two copies, the assembly has one.
#                            The alignment is perfectly colinear; only depth
#                            shows it (2x on the sample's own assembly).
#   whole-chromosome loss     a missing accessory chromosome is an absence, so
#                            no transition exists to classify. Only depth, and
#                            specifically the FRACTION OF BINS AT ZERO,
#                            separates a lost chromosome from one that is
#                            merely under-represented.
#
#   bash 03_depth.sh --todo
#   bash 03_depth.sh
#   ONLY=IPO323_WT_18C_R3_SC2 bash 03_depth.sh
#   FORCE=1 bash 03_depth.sh
#
# Per sample, in $OUT_DIR/<sample>/:
#   <sample>.self.bin<N>.{all.tsv,flagged.bed}   reads vs its own assembly
#   <sample>.vsREF.bin<N>.{all.tsv,flagged.bed}  reads vs the reference/parent
#   <sample>.chromosomes.tsv                     per-chromosome verdict
#   <sample>.dups.*                              collapsed vs expanded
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
ASM_DIR="${ASM_DIR:-}"
OUT_DIR="${REARR_OUT:-}"
if [[ -z "$OUT_DIR" && -n "${RESULTS_DIR:-}" ]]; then
    OUT_DIR="$RESULTS_DIR/3_rearrangements"
fi
LOG_DIR="$OUT_DIR/logs"
HELPERS="${HELPERS:-$HERE/helpers}"

# <sample>.bam: reads vs the sample's OWN assembly (18_check_final.sh output)
BAM_DIR="${BAM_DIR:-}"
BAM_SUFFIX="${BAM_SUFFIX:-.bam}"
# <sample>.bam: the same reads vs the REFERENCE (12_mapping_references.sh).
# Without it the collapsed/expanded split cannot be made - self depth alone
# cannot tell a collapsed duplication from a genuine single copy at 2x.
REF_BAM_DIR="${REF_BAM_DIR:-}"
# The reference-mapped BAMs are named after the reference, which differs by
# strain, so one suffix cannot match them all. Tried in order, first that
# exists wins; %s is the sample name.
REF_BAM_PATTERNS="${REF_BAM_PATTERNS:-%s.vsREF_IPO323.bam %s.vsREF_IR0126B_wchr22_+mt.bam %s.vsREF.bam %s${REF_BAM_SUFFIX:-.bam}}"

BIN_SIZE="${BIN_SIZE:-1000}"
DEPTH_MAPQ="${DEPTH_MAPQ:-1}"
DUP_RATIO="${DUP_RATIO:-1.8}"
ZERO_FRAC="${ZERO_FRAC:-0.80}"    # bins at zero before a chromosome is LOST
LOW_RATIO="${LOW_RATIO:-0.60}"
HIGH_RATIO="${HIGH_RATIO:-1.60}"
THREADS="${THREADS:-4}"
TIME="${TIME:-6:00:00}"
MEM_PER_CPU="${MEM_PER_CPU:-8G}"

miss=()
for v in SAMPLES ASM_DIR OUT_DIR BAM_DIR; do [[ -n "${!v}" ]] || miss+=("$v"); done
if (( ${#miss[@]} )); then
    echo "ERROR: could not resolve: ${miss[*]}" >&2
    case " ${miss[*]} " in
      *" BAM_DIR "*) echo "  set BAM_DIR=<dir with <sample>$BAM_SUFFIX vs own assembly>" >&2 ;;
    esac
    exit 1
fi
[[ -s "$SAMPLES" ]] || {
    echo "ERROR: samples table not found or empty: $SAMPLES" >&2
    echo "       set REARR_SAMPLE_TABLE=<path> in 00_config.sh" >&2
    exit 1; }
mkdir -p "$OUT_DIR" "$LOG_DIR"

for h in coverage_bins.py chrom_depth.py n_regions.py; do
    [[ -f "$HELPERS/$h" ]] || { echo "ERROR: not found: $HELPERS/$h" >&2; exit 1; }
done

# This table may have no header row. When it does, columns are found by name;
# when it does not, these positions are used. Override in 00_config.sh if the
# layout differs.
COL_SAMPLE="${COL_SAMPLE:-1}"
COL_STRAIN="${COL_STRAIN:-2}"
COL_GENOTYPE="${COL_GENOTYPE:-3}"
COL_ASSEMBLY="${COL_ASSEMBLY:-4}"

samples()     { awk 'NF && $1 !~ /^#/ {print $1}' "$SAMPLES"; }
col_of() {   # header name -> column index; positional fallback if no header
    local want="$1" c
    c=$(awk -F'	' -v want="$want" '/^#/ && !d {
        for (i = 1; i <= NF; i++) {
            h = $i; sub(/^#[ 	]*/, "", h); gsub(/^[ 	]+|[ 	]+$/, "", h)
            if (h == want) { print i; d = 1 }
        }
    }' "$SAMPLES")
    if [[ -n "$c" ]]; then printf '%s
' "$c"; return; fi
    case "$want" in
        sample)   printf '%s
' "$COL_SAMPLE" ;;
        strain)   printf '%s
' "$COL_STRAIN" ;;
        genotype) printf '%s
' "$COL_GENOTYPE" ;;
        assembly) printf '%s
' "$COL_ASSEMBLY" ;;
        *)        printf '' ;;
    esac
}
field_of() { awk -F'\t' -v s="$1" -v c="$2" '!/^#/ && $1 == s {print $c; exit}' "$SAMPLES"; }
asm_of() {
    local s="$1" c f
    c=$(col_of assembly)
    if [[ -n "$c" ]]; then f=$(field_of "$s" "$c"); fi
    [[ -n "${f:-}" ]] || f="$s.final.fa"
    [[ "$f" == /* ]] || f="$ASM_DIR/$f"
    printf '%s\n' "$f"
}
bam_of()     { printf '%s\n' "$BAM_DIR/$1$BAM_SUFFIX"; }
ref_bam_of() {   # sample -> first matching reference-mapped BAM, or nothing
    [[ -n "$REF_BAM_DIR" ]] || return 0
    local s="$1" pat f
    for pat in $REF_BAM_PATTERNS; do
        f="$REF_BAM_DIR/${pat//%s/$s}"
        [[ -s "$f" ]] && { printf '%s\n' "$f"; return 0; }
    done
    return 0
}

ready()    { [[ -s "$(bam_of "$1")" && -s "$(asm_of "$1")" ]]; }
row_done() { [[ -s "$OUT_DIR/$1/$1.chromosomes.tsv" ]]; }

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
            [[ -s "$(bam_of "$s")" ]] || r="no BAM at $(bam_of "$s")"
            [[ -s "$(asm_of "$s")" ]] || r="${r:+$r; }no assembly"
            echo "  not ready: $s ($r)"
        fi
    done
    if [[ -z "$REF_BAM_DIR" ]]; then
        echo
        echo "NOTE: REF_BAM_DIR is unset, so only the self mapping runs."
        echo "      Chromosome presence/absence still works, but from the"
        echo "      sample's own assembly, which cannot show a chromosome that"
        echo "      is missing from that assembly. The collapsed vs expanded"
        echo "      split does NOT work at all: it needs both mappings."
    else
        nomap=()
        for s in $(samples); do
            [[ -n "${ONLY:-}" && "$s" != "${ONLY}" ]] && continue
            ready "$s" || continue
            b=$(ref_bam_of "$s" || true)
            [[ -n "$b" && -s "$b" ]] || nomap+=("$s")
        done
        if (( ${#nomap[@]} )); then
            echo
            echo "NOTE: no reference-mapped BAM for ${#nomap[@]} sample(s):"
            printf '        %s\n' "${nomap[@]}"
            echo "      Looked in $REF_BAM_DIR for: $REF_BAM_PATTERNS"
            echo "      Those samples get chromosome verdicts from the self"
            echo "      mapping only, and no collapsed/expanded split."
        fi
    fi
    echo "Tasks: ${#TODO[@]}"
    (( ${#TODO[@]} )) || { echo "nothing to do"; exit 0; }
    for s in "${TODO[@]}"; do printf '  %s\n' "$s"; done
    LIST="$OUT_DIR/.depth.$(date +%s).txt"
    printf '%s\n' "${TODO[@]}" > "$LIST"
    if [[ -n "${DRY:-}" ]]; then
        echo "DRY set: nothing submitted. Task list at $LIST"; exit 0
    fi
    jid=$(sbatch --parsable --job-name=rearr_depth \
        --array="1-${#TODO[@]}" \
        --time="$TIME" --cpus-per-task="$THREADS" --mem-per-cpu="$MEM_PER_CPU" \
        --output="$LOG_DIR/depth_%A_%a.log" \
        --export=ALL,TODO_LIST="$LIST",REARR_SCRIPTS="$HERE" \
        "$HERE/$(basename "${BASH_SOURCE[0]}")")
    echo "submitted: $jid"
    echo "logs: $LOG_DIR/depth_${jid}_*.log"
    exit 0
fi

# ---------------------------------------------------------------- task
LIST="${TODO_LIST:?TODO_LIST not set}"
SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[[ -n "$SAMPLE" ]] || { echo "ERROR: no task at index $SLURM_ARRAY_TASK_ID" >&2; exit 1; }

ASM=$(asm_of "$SAMPLE")
SELF_BAM=$(bam_of "$SAMPLE")
REF_BAM=$(ref_bam_of "$SAMPLE" || true)
S_OUT="$OUT_DIR/$SAMPLE"
mkdir -p "$S_OUT"
TAG="bin$(( BIN_SIZE / 1000 ))kb"
[[ "$BIN_SIZE" -lt 1000 ]] && TAG="bin${BIN_SIZE}bp"

echo "=============================================================="
echo " $SAMPLE   (array task ${SLURM_ARRAY_TASK_ID})"
echo "=============================================================="
echo "  assembly : $ASM"
echo "  self BAM : $SELF_BAM"
echo "  ref BAM  : ${REF_BAM:-none - collapsed/expanded split unavailable}"
echo "  bins     : $BIN_SIZE bp, MAPQ >= $DEPTH_MAPQ"
echo

load_tools
# after load_tools: PY_BIN is only exported there
PY="${PY_BIN:-python3}"
[[ -n "$PY" ]] || { echo "ERROR: no python found" >&2; exit 1; }

# --- N runs, so gaps are not mistaken for zero coverage -------------------
NBED="$S_OUT/$SAMPLE.N.bed"
if [[ ! -s "$NBED" || -n "${FORCE:-}" ]]; then
    "$PY" "$HELPERS/n_regions.py" "$ASM" > "$NBED"
fi
echo "N runs: $(wc -l < "$NBED")"

# --- binned depth ---------------------------------------------------------
SELF_PREFIX="$S_OUT/$SAMPLE.self.$TAG"
if [[ ! -s "$SELF_PREFIX.all.tsv" && ! -s "$SELF_PREFIX.all.tsv.gz" ]] || [[ -n "${FORCE:-}" ]]; then
    set -x
    "$PY" "$HELPERS/coverage_bins.py" --bam "$SELF_BAM" --out "$SELF_PREFIX" \
        --bin-size "$BIN_SIZE" --mapq "$DEPTH_MAPQ" --n-bed "$NBED" \
        --dup-ratio "$DUP_RATIO"
    set +x
else
    echo "self depth: exists, reusing"
fi

REF_PREFIX=""
if [[ -n "$REF_BAM" && -s "$REF_BAM" ]]; then
    REF_PREFIX="$S_OUT/$SAMPLE.vsREF.$TAG"
    if [[ ! -s "$REF_PREFIX.all.tsv" && ! -s "$REF_PREFIX.all.tsv.gz" ]] || [[ -n "${FORCE:-}" ]]; then
        set -x
        "$PY" "$HELPERS/coverage_bins.py" --bam "$REF_BAM" --out "$REF_PREFIX" \
            --bin-size "$BIN_SIZE" --mapq "$DEPTH_MAPQ" --dup-ratio "$DUP_RATIO"
        set +x
    else
        echo "ref depth: exists, reusing"
    fi
elif [[ -n "$REF_BAM" ]]; then
    echo "WARNING: REF_BAM_DIR is set but $REF_BAM is missing or empty." >&2
    echo "         Chromosome verdicts below are from the SELF mapping, which" >&2
    echo "         cannot show a chromosome absent from the assembly itself." >&2
fi

pick_all() {   # prefix -> the .all.tsv, gzipped or not
    local p="$1"
    if [[ -s "$p.all.tsv" ]]; then printf '%s\n' "$p.all.tsv"
    elif [[ -s "$p.all.tsv.gz" ]]; then printf '%s\n' "$p.all.tsv.gz"
    fi
}

# --- per-chromosome verdict ----------------------------------------------
# Prefer the reference mapping: a chromosome missing from the sample's own
# assembly has no sequence to have depth on, so the self mapping cannot
# distinguish "lost from the genome" from "lost from the assembly".
CHR_SRC="self"
ALL=$(pick_all "$SELF_PREFIX")
if [[ -n "$REF_PREFIX" ]]; then
    a=$(pick_all "$REF_PREFIX")
    if [[ -n "$a" ]]; then ALL="$a"; CHR_SRC="reference"; fi
fi
[[ -n "$ALL" ]] || { echo "ERROR: no .all.tsv produced" >&2; exit 1; }

echo
echo "--- per-chromosome depth (from the $CHR_SRC mapping) ---"
CHR_OUT="$S_OUT/$SAMPLE.chromosomes.tsv"
"$PY" "$HELPERS/chrom_depth.py" --all-tsv "$ALL" \
    --zero-frac "$ZERO_FRAC" --low "$LOW_RATIO" --high "$HIGH_RATIO" \
    | tee "$CHR_OUT.raw"
# keep a machine-readable copy with the source recorded
{
    printf '# sample\t%s\n# source\t%s\n# all_tsv\t%s\n' "$SAMPLE" "$CHR_SRC" "$ALL"
    cat "$CHR_OUT.raw"
} > "$CHR_OUT"
rm -f "$CHR_OUT.raw"

echo
if grep -qiE '(^|[[:space:]])LOST([[:space:]]|$)' "$CHR_OUT"; then
    echo "CHROMOSOMES CALLED LOST:"
    grep -iE '(^|[[:space:]])LOST([[:space:]]|$)' "$CHR_OUT" | sed 's/^/  /'
    echo "  (a lost accessory chromosome is an event in its own right, and"
    echo "   leaves no junction for 02_breakpoints.sh to find)"
else
    echo "no chromosome called LOST"
fi

# --- collapsed vs expanded duplications ----------------------------------
echo
SELF_FLAGS="$SELF_PREFIX.flagged.bed"
PAF="$S_OUT/$SAMPLE.vsparent.paf"
[[ -s "$PAF" ]] || PAF="$S_OUT/$SAMPLE.vsref.paf"
if [[ -z "$REF_PREFIX" ]]; then
    echo "--- duplications: skipped, no reference mapping ---"
    echo "    self depth alone cannot separate a collapsed duplication from"
    echo "    a single copy that happens to sit at 2x. Set REF_BAM_DIR."
elif [[ ! -s "$PAF" ]]; then
    echo "--- duplications: skipped, no PAF ---"
    echo "    run 01_pafs.sh (or 02_breakpoints.sh) first; expected $PAF"
elif [[ ! -f "$HELPERS/classify_dups.py" ]]; then
    echo "--- duplications: skipped, classify_dups.py not in $HELPERS ---"
else
    REF_FLAGS="$REF_PREFIX.flagged.bed"
    if [[ -s "$SELF_FLAGS" && -s "$REF_FLAGS" ]]; then
        echo "--- duplications: collapsed vs expanded ---"
        set -x
        "$PY" "$HELPERS/classify_dups.py" \
            --self-flags "$SELF_FLAGS" \
            --ref-flags "$REF_FLAGS" \
            --paf "$PAF" \
            --out "$S_OUT/$SAMPLE.dups"
        set +x
    else
        echo "--- duplications: skipped, flag files missing ---"
        [[ -s "$SELF_FLAGS" ]] || echo "    missing: $SELF_FLAGS"
        [[ -s "$REF_FLAGS" ]]  || echo "    missing: $REF_FLAGS"
    fi
fi

echo
echo "done: $SAMPLE"