#!/bin/bash
# =============================================================================
# 08 - PAF and SV calls: staged scaffolds vs the strain reference
#
#   One task per SAMPLE (not per mapping row): this aligns assemblies to
#   references, so the 18-row mapping table does not apply.
#
#   Per sample, from two minimap2 runs of the same pair:
#     <sample>.vsREF_<ref>.paf        -cx asm5 --secondary=no, WITH CIGAR
#     <sample>.vsREF_<ref>.srt.bam    -a -x asm5 --cs -r2k, sorted + indexed
#     <sample>.sv.vcf                 svim-asm haploid (DEL/INS/DUP/INV/BND)
#
#   The -c is not optional. validate_rearrangements.py projects self-mapping
#   flags through the PAF's cg:Z CIGAR, and a PAF written without it silently
#   yields "0 projected" for every flag rather than an error.
#
#   svim-asm wants its own output directory per sample, so each gets a
#   subdirectory and the VCF is copied up to <sample>.sv.vcf for the next step.
#
# Usage:
#   bash 08_paf_vcf.sh --make-table   # one row per sample -> samples_asm.tsv
#   bash 08_paf_vcf.sh --todo         # rows whose PAF or VCF is missing
#   sbatch --array=1-9 08_paf_vcf.sh
#   bash 08_paf_vcf.sh <row>          # one row, no SLURM
# =============================================================================
#SBATCH --job-name=08_pafvcf
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:10:00
#SBATCH --output=/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/2_results/logs/08_pafvcf_%A_%a.log

set -euo pipefail

_self_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
case "$_self_dir" in /var/spool/*|/tmp/slurmd*) _self_dir="" ;; esac
SCRIPTS="${SCRIPTS:-${_self_dir:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts}}"
source "$SCRIPTS/00_config.sh"

# Same convention as 06_mapping.sh: BASE is the directory above 0_assemblies.
SCAF_DIR="${SCAF_DIR:-$BASE/0_assemblies/0_data/yahs_scaffolds}"
MAP_REF_DIR="${MAP_REF_DIR:-$BASE/0_assemblies/0_data/references}"
OUT_DIR="${OUT_DIR:-$WORK/06_paf_vcf}"
TABLE="${TABLE:-$SCRIPTS/samples_asm.tsv}"
MAP_REF_IPO323="${MAP_REF_IPO323:-$MAP_REF_DIR/IPO323.fa}"
MAP_REF_IR0126B="${MAP_REF_IR0126B:-$MAP_REF_DIR/IR0126B_wchr22_+mt.fa}"

# Same mapping as 06_mapping.sh: sample -> the assembly it owns, and the two
# dim2 parents that have no assembly of their own and borrow the WT parent's.
asm_name() {
    case "$1" in
        IPO323_WT_parent)        echo "IPO323_WT_parent" ;;
        IPO323_WT_18C_R3_SC2)    echo "IPO323_WT_R3_SC2" ;;
        IPO323_WT_28C_R3_SC2)    echo "IPO323_WT_28C_R3_SC2" ;;
        IPO323_dim2_18C_R2_SC1)  echo "IPO323+dim2_R2_SC1" ;;
        IPO323_dim2_parent)      echo "IPO323_WT_parent" ;;
        IR0126B_WT_parent)       echo "IR0126B_WT_parent" ;;
        IR0126B_WT_18C_R2_SC2)   echo "IR0126B_WT_R2_SC2" ;;
        IR0126B_dim2_18C_R2_SC3) echo "IR0126B-dim2_R2_SC3" ;;
        IR0126B_dim2_parent)     echo "IR0126B_WT_parent" ;;
        *)                       echo "" ;;
    esac
}
own_asm() {   # false for the two borrowers: their scaffolds are the parent's
    case "$1" in IPO323_dim2_parent|IR0126B_dim2_parent) return 1 ;; *) return 0 ;; esac
}
ref_for() {
    case "$1" in
        IPO323*)  echo "$MAP_REF_IPO323" ;;
        IR0126B*) echo "$MAP_REF_IR0126B" ;;
        *)        echo "" ;;
    esac
}
tag_for() { echo "$1.vsREF_$(basename "$2" .fa)"; }
# all_indices returns an sbatch range ("1-9"), not a comma list.
expand_idx() {
    tr , '\n' <<<"$1" | while read -r f; do
        [[ -z "$f" ]] && continue
        if [[ "$f" == *-* ]]; then seq "${f%%-*}" "${f##*-}"; else echo "$f"; fi
    done | sort -n -u
}

# ---- table: one row per sample that owns an assembly ------------------------
# The borrowers are left out deliberately. Aligning the WT parent's scaffolds
# to the reference a second time under the dim2 parent's name would produce a
# duplicate PAF and VCF, and the rearrangements would be the parent's.
if [[ "${1:-}" == "--make-table" ]]; then
    mkdir -p "$(dirname "$TABLE")"
    { echo -e "#sample\tassembly_fasta\treference"
      for i in $(expand_idx "$(all_indices)"); do
          s=$(sample_field "$i" 1); [[ -n "$s" ]] || continue
          own_asm "$s" || { echo "  skip $s (borrows an assembly)" >&2; continue; }
          a=$(asm_name "$s")
          [[ -n "$a" ]] || { echo -e "$s\tUNRESOLVED\tUNRESOLVED"; continue; }
          fa="$SCAF_DIR/${a}_yahs_scaffolds_final.fa"
          [[ -s "$fa" ]] || fa="UNRESOLVED"
          r=$(ref_for "$s"); [[ -s "$r" ]] || r="UNRESOLVED"
          echo -e "$s\t$fa\t$r"
      done
    } > "$TABLE"
    if command -v column >/dev/null 2>&1; then column -t -s$'\t' "$TABLE"; else cat "$TABLE"; fi
    grep -q UNRESOLVED "$TABLE" && echo "FIX the UNRESOLVED rows before submitting." >&2
    echo "Submit with: sbatch --array=1-$(grep -vc '^#' "$TABLE") $0"
    exit 0
fi

# Needs BOTH: a row that produced only the PAF (svim-asm absent) stays
# outstanding, so installing it and re-running picks up exactly those rows.
row_done() {   # sample reference
    local tag; tag=$(tag_for "$1" "$2")
    [[ -s "$OUT_DIR/$tag.paf" && -s "$OUT_DIR/$1.sv.vcf" ]] || return 1
    # A PAF without cg:Z is useless downstream, so treat it as not done.
    grep -qm1 'cg:Z:' "$OUT_DIR/$tag.paf" || return 1
    return 0
}

if [[ "${1:-}" == "--todo" ]]; then
    [[ -s "$TABLE" ]] || { echo "missing $TABLE (run --make-table first)" >&2; exit 1; }
    n=0; todo=""
    while IFS=$'\t' read -r SAMPLE FASTA REF; do
        n=$((n + 1))
        if [[ -z "${FORCE:-}" ]] && row_done "$SAMPLE" "$REF"; then continue; fi
        todo+="${todo:+,}$n"
    done < <(grep -v '^#' "$TABLE")
    cnt=0; [[ -n "$todo" ]] && cnt=$(tr ',' '\n' <<<"$todo" | wc -l | tr -d ' ')
    echo "$todo"
    echo "paf/vcf: $cnt of $n rows to do" >&2
    exit 0
fi

# ------------------------------------------------------------- array task ----
ROW_ID="${SLURM_ARRAY_TASK_ID:-${1:-}}"
[[ -n "$ROW_ID" ]] || { echo "usage: $0 --make-table | --todo | <row>" >&2; exit 1; }
[[ -s "$TABLE" ]] || { echo "missing $TABLE (run --make-table first)" >&2; exit 1; }

row=$(grep -v '^#' "$TABLE" | sed -n "${ROW_ID}p")
[[ -n "$row" ]] || { echo "no row ${ROW_ID} in $TABLE" >&2; exit 1; }
IFS=$'\t' read -r SAMPLE FASTA REF <<< "$row"
for v in FASTA REF; do
    [[ "${!v}" != UNRESOLVED ]] || { echo "ERROR: $SAMPLE has no $v" >&2; exit 1; }
    [[ -s "${!v}" ]] || { echo "ERROR: missing ${!v}" >&2; exit 1; }
done

TAG=$(tag_for "$SAMPLE" "$REF")
mkdir -p "$OUT_DIR" "$LOGS"
T=${SLURM_CPUS_PER_TASK:-8}
PAF="$OUT_DIR/$TAG.paf"
BAM="$OUT_DIR/$TAG.srt.bam"
SVDIR="$OUT_DIR/svim_$SAMPLE"

echo "[$(date)] $SAMPLE"
echo "  assembly : $FASTA"
echo "  reference: $REF"
echo "  paf      : $PAF"
echo "  vcf      : $OUT_DIR/$SAMPLE.sv.vcf"

command -v minimap2 >/dev/null 2>&1 || gdc_modules ${ALN_MODULES:-minimap2 samtools}
command -v samtools >/dev/null 2>&1 || gdc_modules samtools
if command -v conda >/dev/null 2>&1 && ! command -v svim-asm >/dev/null 2>&1; then
    set +u; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "${SPAN_ENV:-WP3}"; set -u
fi
# Not fatal: the PAF is independent of svim-asm, and classify_dups.py needs
# only the PAF. Make what we can, and let 09 skip the part that needs the VCF.
HAVE_SVIM=yes
command -v svim-asm >/dev/null 2>&1 || {
    HAVE_SVIM=no
    echo "WARNING: svim-asm is not on PATH, so no VCF will be made for this" >&2
    echo "         sample. The PAF is still written, which is all that" >&2
    echo "         classify_dups.py needs. To install it:" >&2
    echo "           conda activate ${SPAN_ENV:-WP3}" >&2
    echo "           mamba install -c bioconda -c conda-forge svim-asm" >&2
    echo "           # or: pip install svim-asm" >&2; }
minimap2 --version; samtools --version | head -1

# ---- 1. PAF, with CIGAR ------------------------------------------------------
# -c emits cg:Z. Without it every downstream projection silently finds nothing.
echo
echo "[$(date +%H:%M:%S)] PAF"
minimap2 -cx asm5 --secondary=no -t "$T" "$REF" "$FASTA" \
    2> "$OUT_DIR/$TAG.paf.log" > "$PAF.tmp"
grep -qm1 'cg:Z:' "$PAF.tmp" || { echo "ERROR: no cg:Z in the PAF; -c did not take effect" >&2; exit 1; }
mv "$PAF.tmp" "$PAF"
echo "  $(wc -l < "$PAF") alignment blocks"

if [[ "$HAVE_SVIM" == no ]]; then
    echo
    echo "[$(date)] PAF only (no svim-asm): $PAF"
    echo "  install svim-asm and re-run this row for the VCF."
    exit 0
fi

# ---- 2. BAM for svim-asm -----------------------------------------------------
echo
echo "[$(date +%H:%M:%S)] BAM for SV calling"
# -m 1G x 4 threads, not 2G x 8: sort -m is per thread (see 06_mapping.sh).
minimap2 -a -x asm5 --cs -r2k -t "$T" "$REF" "$FASTA" \
      2> "$OUT_DIR/$TAG.sam.log" \
  | samtools sort -@ "${SORT_T:-4}" -m "${SORT_MEM:-1G}" -T "$OUT_DIR/tmp_$TAG" -o "$BAM.tmp.bam" -
mv "$BAM.tmp.bam" "$BAM"
samtools index -@ "$T" "$BAM"
samtools quickcheck "$BAM" || { echo "ERROR: $BAM failed quickcheck" >&2; exit 1; }

# ---- 3. svim-asm -------------------------------------------------------------
echo
echo "[$(date +%H:%M:%S)] svim-asm haploid"
rm -rf "${SVDIR:?}"
mkdir -p "$SVDIR"
svim-asm haploid "$SVDIR" "$BAM" "$REF"
[[ -s "$SVDIR/variants.vcf" ]] || { echo "ERROR: svim-asm wrote no variants.vcf" >&2; exit 1; }
cp "$SVDIR/variants.vcf" "$OUT_DIR/$SAMPLE.sv.vcf"

echo
awk '!/^#/{n[$5 ~ /[][]/ ? "BND" : "other"]++}
     !/^#/ && match($8, /SVTYPE=[A-Z]+/) {t[substr($8, RSTART+7, RLENGTH-7)]++}
     END{printf "  variants: "; for (k in t) printf "%s=%d ", k, t[k]; print ""}' \
    "$OUT_DIR/$SAMPLE.sv.vcf"
echo "[$(date)] done: $OUT_DIR/$SAMPLE.*"