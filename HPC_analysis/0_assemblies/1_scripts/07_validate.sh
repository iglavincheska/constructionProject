#!/bin/bash
# =============================================================================
# 09 - Rearrangement validation and duplication classification
#
#   One task per sample, reading what 07 and 08 produced:
#
#   validate_rearrangements.py   self flags + ref flags + VCF + PAF
#       -> <sample>.rearrangement_check.tsv
#          CONFIRMED | JOIN_NOT_SPANNED | NO_BND | NO_BND_AND_BREAK |
#          MATCHED_OTHER_SVTYPE | BND_NOT_SUPPORTED | UNEXPECTED_BREAK
#
#   classify_dups.py             self flags + ref flags + PAF (+ ref median)
#       -> <sample>.dup_classification.tsv
#          COLLAPSED_CNV | EXPANDED_CNV | COLLAPSED_SAME_CN |
#          EXPANDED_SAME_CN | DIVERGED_CNV | UNPROJECTED
#       -> <sample>.collapsed.{ref,asm}.bed, .expanded.asm.bed, .resolved_dup.bed
#
#   --ref-median is derived here from the sample's own vsREF 1 kb table rather
#   than copied out of a log: width-weighted median of mean_depth over bins not
#   flagged N_GAP, which is what coverage_bins.py computes internally. It is
#   what turns ref depth into est_copy_number, so a wrong value silently
#   rescales every copy-number estimate.
#
#   The two dim2 parents have no assembly of their own. Their "self" flags are
#   .vsWTparent, and they have no PAF, so neither tool can run for them -
#   they are reported as skipped, not failed.
#
# Usage:
#   bash 09_validate.sh               # ALL samples, one process (the default).
#                                     # Seconds per sample, so this is fine on
#                                     # a login node.
#   bash 09_validate.sh --todo        # rows with missing outputs
#   bash 09_validate.sh <row>         # one row only, for debugging
# =============================================================================
#SBATCH --job-name=09_validate
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=8G
#SBATCH --time=01:00:00
# Submitted as ONE job, not an array: the work is seconds per sample.
#SBATCH --output=/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/2_results/logs/09_validate_%A_%a.log

set -euo pipefail

_self_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
case "$_self_dir" in /var/spool/*|/tmp/slurmd*) _self_dir="" ;; esac
SCRIPTS="${SCRIPTS:-${_self_dir:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts}}"
source "$SCRIPTS/00_config.sh"

FLAG_DIR="${FLAG_DIR:-$WORK/05_flags}"
PAFVCF_DIR="${PAFVCF_DIR:-$WORK/06_paf_vcf}"
OUT_DIR="${OUT_DIR:-$WORK/07_validation}"
TABLE="${TABLE:-$SCRIPTS/samples_asm.tsv}"
HELPER_DIR="${HELPER_DIR:-$SCRIPTS/helpers}"

PY_REARR="$HELPER_DIR/validate_rearrangements.py"
PY_DUPS="$HELPER_DIR/classify_dups.py"

BIN_LABEL="${BIN_LABEL:-1kb}"      # which flag table to read
SV_TYPES="${SV_TYPES:-BND,INV}"
SLOP="${SLOP:-2000}"
SELF_SLOP="${SELF_SLOP:-5000}"
MIN_BLOCK="${MIN_BLOCK:-1000}"
DUP_MIN_LEN="${DUP_MIN_LEN:-0}"

for f in "$PY_REARR" "$PY_DUPS"; do
    [[ -s "$f" ]] || { echo "ERROR: helper not found: $f" >&2; exit 1; }
done
[[ -s "$TABLE" ]] || { echo "missing $TABLE (run: bash 08_paf_vcf.sh --make-table)" >&2; exit 1; }

# The sample's own-assembly flags are .self, except for the two borrowers.
self_tag() {
    case "$1" in IPO323_dim2_parent|IR0126B_dim2_parent) echo "$1.vsWTparent" ;;
                 *) echo "$1.self" ;; esac
}
has_own_asm() {
    case "$1" in IPO323_dim2_parent|IR0126B_dim2_parent) return 1 ;; *) return 0 ;; esac
}
flags_for() { echo "$FLAG_DIR/$1.bin$BIN_LABEL.flagged.merged.tsv"; }
ref_tag()   { echo "$1.vsREF_$(basename "$2" .fa)"; }

row_done() {  # sample reference
    [[ -s "$OUT_DIR/$1.dup_classification.tsv" ]] || return 1
    # Only require the rearrangement table where a VCF exists to make it from,
    # so missing svim-asm does not leave every row permanently outstanding.
    if [[ -s "$PAFVCF_DIR/$1.sv.vcf" ]]; then
        [[ -s "$OUT_DIR/$1.rearrangement_check.tsv" ]] || return 1
    fi
    return 0
}

if [[ "${1:-}" == "--todo" ]]; then
    n=0; todo=""
    while IFS=$'\t' read -r SAMPLE FASTA REF; do
        n=$((n + 1))
        if [[ -z "${FORCE:-}" ]] && row_done "$SAMPLE" "$REF"; then continue; fi
        todo+="${todo:+,}$n"
    done < <(grep -v '^#' "$TABLE")
    cnt=0; [[ -n "$todo" ]] && cnt=$(tr ',' '\n' <<<"$todo" | wc -l | tr -d ' ')
    echo "$todo"
    echo "validate: $cnt of $n rows to do" >&2
    exit 0
fi

mkdir -p "$OUT_DIR" "$LOGS"
if command -v conda >/dev/null 2>&1; then
    set +u; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "${SPAN_ENV:-WP3}"; set -u
fi

# Both tools are seconds per sample, so the whole set runs in one process. The
# body is a function with its own error handling: in a batch, one bad sample
# must not abort the other six, so failures are collected and reported at the
# end instead of aborting (set -e is off inside run_row for that reason).
run_row() {
  local ROW_ID="$1"
  local row SAMPLE FASTA REF SELF_FLAGS REF_FLAGS PAF VCF HAVE_VCF REF_ALL REF_MEDIAN
  row=$(grep -v '^#' "$TABLE" | sed -n "${ROW_ID}p")
  [[ -n "$row" ]] || { echo "no row ${ROW_ID} in $TABLE" >&2; return 1; }
  IFS=$'\t' read -r SAMPLE FASTA REF <<< "$row"
  set +e
  (
  set -eo pipefail

  SELF_FLAGS=$(flags_for "$(self_tag "$SAMPLE")")
  REF_FLAGS=$(flags_for "$(ref_tag "$SAMPLE" "$REF")")
  PAF="$PAFVCF_DIR/$(ref_tag "$SAMPLE" "$REF").paf"
  VCF="$PAFVCF_DIR/$SAMPLE.sv.vcf"

  echo "[$(date)] $SAMPLE"
  echo "  self flags: $SELF_FLAGS"
  echo "  ref flags : $REF_FLAGS"
  echo "  paf       : $PAF"
  echo "  vcf       : $VCF"

  if ! has_own_asm "$SAMPLE"; then
      echo
      echo "SKIPPED: $SAMPLE has no assembly of its own, so there is no PAF or VCF"
      echo "         to validate against. Its depth flags are in $SELF_FLAGS and"
      echo "         are interpreted against the WT parent, not itself."
      exit 0
  fi
  for v in SELF_FLAGS REF_FLAGS PAF; do
      [[ -s "${!v}" ]] || { echo "ERROR: missing ${!v}" >&2; exit 1; }
  done
  # classify_dups.py reads flags and the PAF only. The VCF is needed just for the
  # rearrangement check, so a missing one costs that step, not the whole row.
  HAVE_VCF=yes
  [[ -s "$VCF" ]] || HAVE_VCF=no
  # A PAF without CIGAR projects nothing and reports it as "0 projected", which
  # reads like a clean result. Fail instead.
  grep -qm1 'cg:Z:' "$PAF" || {
      echo "ERROR: $PAF has no cg:Z CIGAR; re-make it with minimap2 -c" >&2; exit 1; }

  # ---- reference-mapping median depth ----------------------------------------
  REF_ALL="$FLAG_DIR/$(ref_tag "$SAMPLE" "$REF").bin1kb.all.tsv"
  [[ -s "$REF_ALL" ]] || REF_ALL="$REF_ALL.gz"
  [[ -s "$REF_ALL" ]] || { echo "ERROR: no 1kb table for the median: $REF_ALL" >&2; exit 1; }
  REF_MEDIAN=$("$PY_BIN" -c '
  import sys, gzip, numpy as np
  p = sys.argv[1]
  op = gzip.open if p.endswith(".gz") else open
  d, w = [], []
  with op(p, "rt") as fh:
      next(fh)
      for line in fh:
          f = line.rstrip("\n").split("\t")
          if "N_GAP" in f[6]:            # N bins carry no reads by construction
              continue
          d.append(float(f[4])); w.append(int(f[2]) - int(f[1]))
  d = np.asarray(d); w = np.asarray(w, float)
  o = np.argsort(d); d, w = d[o], w[o]
  c = np.cumsum(w)
  print(f"{d[np.searchsorted(c, c[-1] / 2.0)]:.4f}" if len(d) else "0")
  ' "$REF_ALL")
  echo "  ref median depth (1kb, N bins excluded): $REF_MEDIAN"
  awk -v m="$REF_MEDIAN" 'BEGIN{if (m+0 <= 0) {print "ERROR: median depth is 0; copy numbers would be meaningless" > "/dev/stderr"; exit 1}}'

  # ---- rearrangements ---------------------------------------------------------
  echo
  if [[ "$HAVE_VCF" == no ]]; then
      echo "[$(date +%H:%M:%S)] validate_rearrangements.py SKIPPED: no VCF at"
      echo "  $VCF"
      echo "  Install svim-asm, re-run 08 for this row, then re-run this step."
  else
  echo "[$(date +%H:%M:%S)] validate_rearrangements.py"
  "$PY_BIN" "$PY_REARR" \
      --self-flags "$SELF_FLAGS" --ref-flags "$REF_FLAGS" \
      --vcf "$VCF" --paf "$PAF" \
      --out "$OUT_DIR/$SAMPLE" \
      --sv-types "$SV_TYPES" --slop "$SLOP" --self-slop "$SELF_SLOP" \
      --min-block "$MIN_BLOCK"
  fi

  # ---- duplications -----------------------------------------------------------
  echo
  echo "[$(date +%H:%M:%S)] classify_dups.py"
  "$PY_BIN" "$PY_DUPS" \
      --self-flags "$SELF_FLAGS" --ref-flags "$REF_FLAGS" --paf "$PAF" \
      --out "$OUT_DIR/$SAMPLE" \
      --ref-median "$REF_MEDIAN" --slop "$SLOP" --min-block "$MIN_BLOCK" \
      --min-len "$DUP_MIN_LEN"

  echo
  for f in "$OUT_DIR/$SAMPLE.rearrangement_check.tsv" "$OUT_DIR/$SAMPLE.dup_classification.tsv"; do
      [[ -s "$f" ]] || continue
      echo "  $(basename "$f"):"
      awk -F'\t' '
          NR==1 { for (i = 1; i <= NF; i++) if ($i ~ /^(verdict|cls|class|classification)$/) c = i
                  if (!c) c = NF; next }
          { n[$c]++ }
        END { for (k in n) printf "    %-22s %d\n", k, n[k] }' "$f"
done
  )
  local rc=$?
  set -e
  return $rc
}

# ---- one row, or the whole table in one process ----------------------------
ROW_ID="${SLURM_ARRAY_TASK_ID:-}"
case "${1:-}" in
    --all|"") ROW_ID="" ;;
    *)        [[ -n "$ROW_ID" ]] || ROW_ID="$1" ;;
esac

if [[ -n "$ROW_ID" ]]; then
    run_row "$ROW_ID"
    exit $?
fi

# --all (also the default): every row the table holds, or only the outstanding
# ones unless FORCE is set.
n_total=$(grep -vc '^#' "$TABLE")
sel=""
for ((i = 1; i <= n_total; i++)); do
    IFS=$'\t' read -r S F R < <(grep -v '^#' "$TABLE" | sed -n "${i}p")
    if [[ -z "${FORCE:-}" ]] && row_done "$S" "$R"; then continue; fi
    sel+="${sel:+ }$i"
done
if [[ -z "$sel" ]]; then
    echo "nothing to do: every sample already has its validation outputs."
    echo "  re-run with FORCE=1 to redo them."
    exit 0
fi

echo "[$(date)] validating $(wc -w <<<"$sel") of $n_total samples in one process"
echo
failed=""
for i in $sel; do
    echo "================================================================"
    if ! run_row "$i"; then
        S=$(grep -v '^#' "$TABLE" | sed -n "${i}p" | cut -f1)
        echo "  [FAILED] row $i ($S)" >&2
        failed+="${failed:+ }$i:$S"
    fi
    echo
done

echo "================================================================"
if [[ -n "$failed" ]]; then
    echo "FAILED rows: $failed" >&2
    echo "The rest completed; re-run after fixing those." >&2
    exit 1
fi
echo "[$(date)] all samples done: $OUT_DIR"
echo "[$(date)] done: $OUT_DIR/$SAMPLE.*"