#!/bin/bash
# =============================================================================
# 07 - Binned depth, spanning drops and flags from the 06 BAMs
#
#   For each mapping, at every bin size in BIN_SIZES:
#     helpers/coverage_bins.py ->
#       <tag>.bin<size>.all.tsv[.gz]        chrom bin_start bin_end
#                                           spanning_reads mean_depth
#                                           reads_overlapping flag
#       <tag>.bin<size>.flagged.bed         flagged bins only
#       <tag>.bin<size>.depth.bedgraph[.gz]
#     helpers/merge_flagged.py ->
#       <tag>.bin<size>.flagged.merged.tsv  runs of flagged bins collapsed
#   and from the CNV_BIN depth track:
#     helpers/flag_depth_cnv.py ->
#       <tag>.cnv.bed / .cnv.tsv            DUP / DEL regions vs the genome median
#
#   Flags: NO_READS, DEPTH_NO_SPAN (suppressed at sequence ends and N-gap edges,
#   where nothing can span), DUP (> DUP_RATIO x the genome median), N_GAP.
#   Several are joined with ';'.
#
#   The merged tables are what every later step reads, so they are produced here
#   rather than by hand.
#
#   10 bp bins give ~4 million rows per mapping on a 40 Mb genome, so those
#   tables are gzipped. Use them for breakpoint positions; 1 kb for anything
#   genome-wide.
#
# Usage:
#   bash 07_coverage_flags.sh --todo     # rows whose outputs are missing
#   bash 07_coverage_flags.sh --ngaps    # N-run BEDs, once per genome. RUN THIS
#                                        # FIRST: the array must not race to
#                                        # build them.
#   sbatch --array=1-$(grep -vc '^#' .../samples_mapping.tsv) 07_coverage_flags.sh
#   bash 07_coverage_flags.sh <row>      # one row, no SLURM
# =============================================================================
#SBATCH --job-name=07_flags
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:10:00
#SBATCH --output=/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/2_results/logs/07_flags_%A_%a.log

set -euo pipefail

_self_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
case "$_self_dir" in /var/spool/*|/tmp/slurmd*) _self_dir="" ;; esac
SCRIPTS="${SCRIPTS:-${_self_dir:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts}}"

source "$SCRIPTS/00_config.sh"

BAM_DIR="${BAM_DIR:-$WORK/04_mapping}"
OUT_DIR="${OUT_DIR:-$WORK/05_flags}"
NGAP_DIR="${NGAP_DIR:-$OUT_DIR/ngaps}"
TABLE="${TABLE:-$SCRIPTS/samples_mapping.tsv}"
HELPER_DIR="${HELPER_DIR:-$SCRIPTS/helpers}"

PY_COV="$HELPER_DIR/coverage_bins.py"
PY_CNV="$HELPER_DIR/flag_depth_cnv.py"
PY_N="$HELPER_DIR/n_regions.py"
PY_MERGE="$HELPER_DIR/merge_flagged.py"

BIN_SIZES="${BIN_SIZES:-10 1000 5000}"
MAPQ="${MAPQ:-1}"
MIN_DEPTH_FRACTION="${MIN_DEPTH_FRACTION:-0.25}"
DUP_RATIO="${DUP_RATIO:-1.75}"
EDGE_BINS="${EDGE_BINS:-1}"
MIN_N="${MIN_N:-10}"
MERGE_GAP="${MERGE_GAP:-0}"
# bin size whose depth track feeds the CNV caller
CNV_BIN="${CNV_BIN:-1000}"
CNV_HIGH="${CNV_HIGH:-1.5}"
CNV_LOW="${CNV_LOW:-0.5}"
CNV_MIN_LEN="${CNV_MIN_LEN:-10000}"
CNV_MERGE_GAP="${CNV_MERGE_GAP:-5000}"
CNV_N_PAD="${CNV_N_PAD:-1000}"

[[ -s "$TABLE" ]] || { echo "missing $TABLE (run: bash 06_mapping.sh --make-table)" >&2; exit 1; }
for f in "$PY_COV" "$PY_CNV" "$PY_N" "$PY_MERGE"; do
    [[ -s "$f" ]] || { echo "ERROR: helper not found: $f" >&2; exit 1; }
done
mkdir -p "$OUT_DIR" "$NGAP_DIR" "$LOGS"

if command -v conda >/dev/null 2>&1; then
    set +u; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "${SPAN_ENV:-WP3}"; set -u
fi
"$PY_BIN" -c "import pysam, numpy" || {
    echo "ERROR: $PY_BIN lacks pysam/numpy; point PY_BIN at the WP3 env python" >&2; exit 1; }

# ---- N runs, once per distinct genome ---------------------------------------
# Keyed on the fasta's base name so a reference is done once, not once per
# sample mapped against it. Written to a temp file and moved into place, because
# several array tasks share a reference and would otherwise read a half-written
# BED. --ngaps up front is still the right way: this is only a safety net.
ngap_bed() { echo "$NGAP_DIR/$(basename "${1%.fa}").ngaps.bed"; }
ngap_for() {
    local fa="$1" bed; bed=$(ngap_bed "$fa")
    if [[ ! -s "$bed" ]]; then
        "$PY_BIN" "$PY_N" "$fa" --out "$bed.$$.tmp" --min-n "$MIN_N" >&2
        [[ -f "$bed.$$.tmp" ]] || { echo "ERROR: n_regions.py wrote nothing for $fa" >&2; exit 1; }
        mv -f "$bed.$$.tmp" "$bed"
    fi
    echo "$bed"
}

if [[ "${1:-}" == "--ngaps" ]]; then
    grep -v '^#' "$TABLE" | cut -f3 | sort -u | while read -r fa; do
        [[ -s "$fa" ]] || { echo "skip (missing): $fa" >&2; continue; }
        ngap_for "$fa" >/dev/null
    done
    echo "N-run BEDs in $NGAP_DIR"
    exit 0
fi

# ---- what each row is called, and whether it is already done ---------------
bin_label() { if (( $1 % 1000 == 0 )); then echo "$(( $1 / 1000 ))kb"; else echo "$1bp"; fi; }
tag_for() {   # sample target fasta
    case "$2" in
        self)     echo "$1.self" ;;
        wtparent) echo "$1.vsWTparent" ;;
        ref)      echo "$1.vsREF_$(basename "$3" .fa)" ;;
        *)        return 1 ;;
    esac
}
row_done() {  # sample target fasta -> 0 only if every expected output is there
    local tag bin pre; tag=$(tag_for "$1" "$2" "$3") || return 1
    for bin in $BIN_SIZES; do
        pre="$OUT_DIR/$tag.bin$(bin_label "$bin")"
        # .all.tsv is gzipped for small bins, plain for large ones
        [[ -s "$pre.all.tsv" || -s "$pre.all.tsv.gz" ]] || return 1
        [[ -s "$pre.flagged.bed" ]] || return 1
        [[ -s "$pre.flagged.merged.tsv" ]] || return 1
    done
    [[ -s "$OUT_DIR/$tag.cnv.bed" ]] || return 1
    return 0
}

# --todo prints the row numbers whose flag outputs are missing or incomplete,
# as an sbatch --array list. Prints nothing when every row is done. FORCE=1
# reports every row as outstanding.
if [[ "${1:-}" == "--todo" ]]; then
    n=0; todo=""
    while IFS=$'\t' read -r SAMPLE TARGET FASTA READS; do
        n=$((n + 1))
        if [[ -z "${FORCE:-}" ]] && row_done "$SAMPLE" "$TARGET" "$FASTA"; then continue; fi
        todo+="${todo:+,}$n"
    done < <(grep -v '^#' "$TABLE")
    cnt=0; [[ -n "$todo" ]] && cnt=$(tr ',' '\n' <<<"$todo" | wc -l | tr -d ' ')
    echo "$todo"
    echo "flags: $cnt of $n rows to do" >&2
    exit 0
fi

ROW_ID="${SLURM_ARRAY_TASK_ID:-${1:-}}"
[[ -n "$ROW_ID" ]] || { echo "usage: $0 --ngaps | --todo | <row>  (or sbatch --array=...)" >&2; exit 1; }

row=$(grep -v '^#' "$TABLE" | sed -n "${ROW_ID}p")
[[ -n "$row" ]] || { echo "no row ${ROW_ID} in $TABLE" >&2; exit 1; }
IFS=$'\t' read -r SAMPLE TARGET FASTA READS <<< "$row"

TAG=$(tag_for "$SAMPLE" "$TARGET" "$FASTA") \
    || { echo "ERROR: unknown target '$TARGET' (self|wtparent|ref)" >&2; exit 1; }

BAM="$BAM_DIR/${TAG}.bam"
[[ -s "$BAM" ]] || { echo "ERROR: no BAM at $BAM (run 06_mapping.sh first)" >&2; exit 1; }
[[ -s "$FASTA" ]] || { echo "ERROR: missing fasta $FASTA" >&2; exit 1; }

NBED=$(ngap_for "$FASTA")
echo "[$(date)] $TAG"
echo "  bam    : $BAM"
echo "  fasta  : $FASTA"
echo "  N runs : $NBED"

for BIN in $BIN_SIZES; do
    PREFIX="$OUT_DIR/${TAG}.bin$(bin_label "$BIN")"
    echo
    echo "  [$(date +%H:%M:%S)] bin $BIN"
    "$PY_BIN" "$PY_COV" \
        --bam "$BAM" --out "$PREFIX" --bin-size "$BIN" --mapq "$MAPQ" \
        --n-bed "$NBED" --min-depth-fraction "$MIN_DEPTH_FRACTION" \
        --dup-ratio "$DUP_RATIO" --edge-bins "$EDGE_BINS"
    # Collapse runs of flagged bins: every later step reads the merged table.
    "$PY_BIN" "$PY_MERGE" "$PREFIX.flagged.bed" \
        --out "$PREFIX.flagged.merged.tsv" --gap "$MERGE_GAP"
done

# ---- CNV regions from the chosen depth track --------------------------------
CNV_PREFIX="$OUT_DIR/${TAG}.bin$(bin_label "$CNV_BIN")"
DEPTH_BG="$CNV_PREFIX.depth.bedgraph"
[[ -s "$DEPTH_BG" ]] || DEPTH_BG="$DEPTH_BG.gz"
if [[ -s "$DEPTH_BG" ]]; then
    echo
    echo "  [$(date +%H:%M:%S)] CNV regions from $(basename "$DEPTH_BG")"
    "$PY_BIN" "$PY_CNV" \
        --bedgraph "$DEPTH_BG" --fasta "$FASTA" \
        --out "$OUT_DIR/${TAG}" --label "$TAG" \
        --high "$CNV_HIGH" --low "$CNV_LOW" \
        --min-len "$CNV_MIN_LEN" --merge-gap "$CNV_MERGE_GAP" \
        --min-n "$MIN_N" --n-pad "$CNV_N_PAD"
else
    echo "  [WARN] no depth track at $CNV_PREFIX.depth.bedgraph; skipping CNV calls" >&2
fi

echo
echo "[$(date)] done: $OUT_DIR/${TAG}.*"