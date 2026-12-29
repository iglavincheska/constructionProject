#!/usr/bin/env bash
#
# 08_finalize.sh - produce the final assembly for every sample, then check it.
#
# Run separately from run_all.sh: it needs the curation edit files, and those
# are judgement rather than pipeline output.
#
# Two routes to a final assembly, chosen per sample by whether an edit file
# exists in edits/:
#
#   edits/edits_<sample>.tsv present -> build_final_assembly.py applies it,
#                                       naming and orienting every object as
#                                       the edit file specifies, then
#                                       verify_agp.py proves the FASTA matches
#                                       the AGP it claims.
#   no edit file                     -> orient_rename.sh orients and renames
#                                       against the reference, and its output
#                                       becomes the final assembly as-is.
#
# The two must not be combined. An edit file sets orientation and object names
# by hand; re-deriving them from the reference afterwards would silently
# override those decisions.
#
#   bash 08_finalize.sh --todo         # samples still needing a final assembly
#   bash 08_finalize.sh                # build/orient every outstanding sample
#   ONLY=IPO323_WT_18C_R3_SC2 bash 08_finalize.sh
#   FORCE=1 bash 08_finalize.sh        # redo samples that already have one
#   DRY=1 bash 08_finalize.sh          # print the commands, run nothing
#   bash 08_finalize.sh --check        # only the read-level checks
#   NOCHECK=1 bash 08_finalize.sh      # build/orient, skip the checks
#
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "$HERE/00_config.sh"

BUILD="$HERE/helpers/build_final_assembly.py"
VERIFY="$HERE/helpers/verify_agp.py"
ORIENT="$HERE/orient_rename.sh"
CHECK="$HERE/check_final.sh"

SAMPLES="${SAMPLES:-$HERE/samples_asm.tsv}"
EDIT_DIR="${EDIT_DIR:-$HERE/edits}"
ASM_DIR="${ASM_DIR:-$BASE/0_assemblies/0_data/yahs_scaffolds}"
REF_DIR="${REF_DIR:-$BASE/0_assemblies/0_data/references}"
PAF_DIR="${PAF_DIR:-$WORK/06_paf_vcf}"
ORIENT_DIR="${ORIENT_DIR:-$WORK/09_oriented}"
OUT_DIR="${OUT_DIR:-$WORK/12_final}"

mkdir -p "$OUT_DIR"

samples() { awk 'NF && $1 !~ /^#/ {print $1}' "$SAMPLES"; }

ref_for() {
    case "$1" in
        IR0126B*) echo "$REF_DIR/IR0126B_wchr22_+mt.fa" ;;
        *)        echo "$REF_DIR/IPO323.fa" ;;
    esac
}

# Naming has drifted across steps, so try the plausible spellings rather than
# hard-coding one and failing on a file that is sitting right there.
edit_for() {
    local s="$1" c
    for c in "$EDIT_DIR/edits_$s.tsv" "$EDIT_DIR/$s.tsv" "$EDIT_DIR/$s.edits.tsv"; do
        if [[ -s "$c" ]]; then echo "$c"; return 0; fi
    done
    return 1
}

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

asm_for() { echo "$ASM_DIR/${1}_yahs_scaffolds_final.fa"; }

row_done() { [[ -s "$OUT_DIR/$1.final.fa" ]]; }

run() {   # echo and run, or echo only under DRY
    printf '    %s\n' "$*"
    [[ -n "${DRY:-}" ]] || "$@"
}

# ------------------------------------------------------------------- todo ---
if [[ "${1:-}" == "--todo" ]]; then
    [[ -s "$SAMPLES" ]] || { echo "ERROR: no sample table: $SAMPLES" >&2; exit 1; }
    n=0
    for s in $(samples); do
        [[ -n "${ONLY:-}" && "$s" != "${ONLY}" ]] && continue
        if [[ -n "${FORCE:-}" ]] || ! row_done "$s"; then
            if edit_for "$s" >/dev/null; then echo "$s"$'\t'"curate"
            else                              echo "$s"$'\t'"orient"; fi
            n=$(( n + 1 ))
        fi
    done
    echo "$n sample(s) to finalize" >&2
    exit 0
fi

# ------------------------------------------------------------------ check ---
# Read-level validation of the finished assemblies. Separate because it remaps
# reads and is the slow half; --check runs it alone.
run_checks() {
    [[ -x "$CHECK" || -s "$CHECK" ]] || {
        echo "NOTE: $CHECK not found; skipping the read-level checks" >&2; return 0; }
    local s rc=0
    echo
    echo "== check_final =="
    for s in $(samples); do
        [[ -n "${ONLY:-}" && "$s" != "${ONLY}" ]] && continue
        row_done "$s" || { echo "  skipped: $s (no final assembly)"; continue; }
        echo "  $s"
        # check_final.sh takes the sample through ONLY=, matching the other
        # steps. If it instead wants a path, change this one line.
        if [[ -n "${DRY:-}" ]]; then
            echo "    ONLY=$s bash $CHECK"
        elif ! ONLY="$s" bash "$CHECK"; then
            echo "  FAILED: $s" >&2; rc=1
        fi
    done
    return $rc
}

if [[ "${1:-}" == "--check" ]]; then run_checks; exit $?; fi

# ------------------------------------------------------------------ build ---
[[ -s "$SAMPLES" ]] || { echo "ERROR: no sample table: $SAMPLES" >&2; exit 1; }
[[ -s "$BUILD"   ]] || { echo "ERROR: helper not found: $BUILD" >&2; exit 1; }

failed=(); built=0; oriented=0; skipped=0

for s in $(samples); do
    [[ -n "${ONLY:-}" && "$s" != "${ONLY}" ]] && continue
    if [[ -z "${FORCE:-}" ]] && row_done "$s"; then
        echo "skipped: $s (final.fa present)"
        skipped=$(( skipped + 1 )); continue
    fi

    ASM="$(asm_for "$s")"
    REF="$(ref_for "$s")"
    [[ -s "$ASM" ]] || { echo "ERROR: no assembly: $ASM" >&2; failed+=("$s (no assembly)"); continue; }
    [[ -s "$REF" ]] || { echo "ERROR: no reference: $REF" >&2; failed+=("$s (no reference)"); continue; }

    echo
    echo "=============================================================="
    if EDITS="$(edit_for "$s")"; then
        echo " $s   curated"
        echo "=============================================================="
        echo "  edits: $EDITS  ($(grep -c '^PART' "$EDITS") PART rows)"

        PAF_ARGS=()
        if PAF="$(paf_for "$s")"; then
            echo "  paf:   $PAF"
            PAF_ARGS+=(--paf "$PAF")
        else
            echo "  paf:   none found under $PAF_DIR"
        fi

        FA="$OUT_DIR/$s.final.fa"
        AGP="$OUT_DIR/$s.final.agp"

        # NOTE: confirm these two flag names against
        #       python3 "$BUILD" --help
        #       The documented usage line is truncated after --edits.
        if ! run python3 "$BUILD" \
                --asm   "$ASM" \
                --edits "$EDITS" \
                ${PAF_ARGS[@]+"${PAF_ARGS[@]}"} \
                --agp   "$AGP" \
                --out   "$FA"; then
            failed+=("$s (build)"); continue
        fi

        # Prove the FASTA matches the AGP. An edit list that reverse-
        # complements parts and reuses a scaffold twice is exactly where a
        # build silently stops matching what it claims.
        if ! run python3 "$VERIFY" \
                --agp    "$AGP" \
                --final  "$FA" \
                --source "$ASM"; then
            echo "FAILED: $s did not verify; final.fa left in place for inspection" >&2
            failed+=("$s (verify)"); continue
        fi
        built=$(( built + 1 ))

    else
        echo " $s   no edits - orient and rename"
        echo "=============================================================="

        if ! run env ONLY="$s" FORCE="${FORCE:-}" bash "$ORIENT"; then
            failed+=("$s (orient)"); continue
        fi
        SRC="$ORIENT_DIR/$s.oriented.fa"
        if [[ -z "${DRY:-}" && ! -s "$SRC" ]]; then
            echo "ERROR: orient produced no $SRC" >&2
            failed+=("$s (orient, no output)"); continue
        fi
        # Copied, not symlinked: the final set should survive 09_oriented
        # being cleaned out, and a dangling link in a code release is worse
        # than a duplicated FASTA.
        run cp -f "$SRC" "$OUT_DIR/$s.final.fa"
        oriented=$(( oriented + 1 ))
    fi

    if [[ -z "${DRY:-}" && -s "$OUT_DIR/$s.final.fa" ]]; then
        command -v samtools >/dev/null && samtools faidx "$OUT_DIR/$s.final.fa"
    fi
done

echo
echo "--------------------------------------------------------------"
printf 'curated %d, oriented %d, skipped %d, failed %d\n' \
       "$built" "$oriented" "$skipped" "${#failed[@]}"
if (( ${#failed[@]} )); then
    printf '  failed: %s\n' "${failed[@]}" >&2
    echo "nothing checked, because something failed above." >&2
    exit 1
fi
echo "final assemblies in $OUT_DIR"

[[ -n "${NOCHECK:-}" ]] || run_checks