#!/bin/bash
# =============================================================================
# 04 - Stage the YaHS scaffolds, then map reads to them and to the reference
#
#   --stage        copy 03_yahs/<sample>/yahs_scaffolds_final.{fa,agp} into
#                  0_data/yahs_scaffolds/ under the assembly's own name, and
#                  index the FASTA. The AGP travels with the FASTA because
#                  every later rebuild replays it.
#   --make-table   write samples_mapping.tsv, one row per mapping
#   <array task>   map one row
#
#   Two targets per sample:
#     self      the sample's own YaHS scaffolds, COMPLETE - unplaced scaffolds,
#               rDNA and mt included. Reads from sequence that exists only on an
#               unplaced scaffold would otherwise pile onto its closest paralogue
#               in a chromosome and read as a duplication, so the decoys matter.
#     wtparent  for the dim2 parents, which have no assembly of their own: their
#               strain's WT parent assembly, labelled separately because a flag
#               there is ambiguous between an assembly error in the WT parent and
#               a real dim2-versus-WT difference.
#     ref       the strain reference
#
#   Nothing here renames contigs or drops anything: the scaffolds stay as YaHS
#   produced them so every downstream check shares one coordinate system.
#   Renaming, ordering and splitting mt happen at the END of the pipeline, on
#   the final assembly.
#
# Usage:
#   bash 04_mapping.sh --stage
#   bash 04_mapping.sh --make-table          # then CHECK the table
#   sbatch --array=1-$(grep -vc '^#' .../samples_mapping.tsv) 04_mapping.sh
# =============================================================================
#SBATCH --job-name=04_map
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:20:00
#SBATCH --output=/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/2_results/logs/04_map_%A_%a.log

set -euo pipefail

# Under SLURM the script runs from a copy in the spool directory, so BASH_SOURCE
# points at /var/spool/... and not at the script that was submitted.
_self_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
case "$_self_dir" in /var/spool/*|/tmp/slurmd*) _self_dir="" ;; esac
SCRIPTS="${SCRIPTS:-${_self_dir:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts}}"

source "$SCRIPTS/00_config.sh"

# ---- paths (all overridable; 00_config.sh supplies BASE, YAHS_DIR, WORK) -----
SCAF_DIR="${SCAF_DIR:-$BASE/0_assemblies/0_data/yahs_scaffolds}"
MAP_REF_DIR="${MAP_REF_DIR:-$BASE/0_assemblies/0_data/references}"
MAP_OUT="${MAP_OUT:-$WORK/04_mapping}"
TABLE="${TABLE:-$SCRIPTS/samples_mapping.tsv}"

# References for the read mapping. These are NOT ref_of() from 00_config.sh:
# that one points at the upstream assemblies used for decontamination. Every
# coordinate downstream of here is in these two.
MAP_REF_IPO323="${MAP_REF_IPO323:-$MAP_REF_DIR/IPO323.fa}"
MAP_REF_IR0126B="${MAP_REF_IR0126B:-$MAP_REF_DIR/IR0126B_wchr22_+mt.fa}"

map_ref_of() {
    case "$1" in
        IPO323)  echo "$MAP_REF_IPO323" ;;
        IR0126B) echo "$MAP_REF_IR0126B" ;;
        *)       echo "" ;;
    esac
}

# ---- read set -> assembly name ----------------------------------------------
# The assembly is named for the evolved line, the read set for the sequencing
# run, and the two do not follow one rule (IPO323_WT_18C_R3_SC2 produced the
# assembly IPO323_WT_R3_SC2). Spelled out so a mismatch is visible rather than
# guessed. A read set with no assembly of its own prints nothing and gets a
# ref row only.
asm_name() {
    case "$1" in
        IPO323_WT_parent)        echo "IPO323_WT_parent" ;;
        IPO323_WT_18C_R3_SC2)    echo "IPO323_WT_R3_SC2" ;;
        IPO323_WT_28C_R3_SC2)    echo "IPO323_WT_28C_R3_SC2" ;;
        IPO323_dim2_18C_R2_SC1)  echo "IPO323+dim2_R2_SC1" ;;
        IPO323_dim2_parent)      echo "IPO323_WT_parent" ;;    # borrows, see own_asm
        IR0126B_WT_parent)       echo "IR0126B_WT_parent" ;;
        IR0126B_WT_18C_R2_SC2)   echo "IR0126B_WT_R2_SC2" ;;
        IR0126B_dim2_18C_R2_SC3) echo "IR0126B-dim2_R2_SC3" ;;
        IR0126B_dim2_parent)     echo "IR0126B_WT_parent" ;;    # borrows, see own_asm
        *)                       echo "" ;;
    esac
}

# Is asm_name's answer this sample's OWN assembly? The dim2 parents are mapped
# to their strain's WT parent assembly instead, so the comparison is still
# useful but it is not a self comparison: a flag there is ambiguous between an
# error in the WT parent assembly and a real dim2-versus-WT difference. They
# are labelled vsWTparent rather than self so that never gets forgotten.
own_asm() {
    case "$1" in
        IPO323_dim2_parent|IR0126B_dim2_parent) return 1 ;;
        *) return 0 ;;
    esac
}

scaf_fa()  { echo "$SCAF_DIR/$1_yahs_scaffolds_final.fa"; }
scaf_agp() { echo "$SCAF_DIR/$1_yahs_scaffolds_final.agp"; }

# ---------------------------------------------------------------- stage ------
if [[ "${1:-}" == "--stage" ]]; then
    mkdir -p "$SCAF_DIR"
    echo "Staging YaHS scaffolds"
    echo "  from: $YAHS_DIR/<sample>/yahs_scaffolds_final.{fa,agp}"
    echo "  to  : $SCAF_DIR/<assembly>_yahs_scaffolds_final.{fa,agp}"
    echo
    command -v samtools >/dev/null 2>&1 || gdc_modules samtools
    n=0
    for i in $(seq 1 "$(n_samples)"); do
        s=$(sample_field "$i" 1)
        a=$(asm_name "$s")
        if [[ -z "$a" ]]; then
            echo "  skip   $s (no assembly)"
            continue
        fi
        if ! own_asm "$s"; then
            echo "  skip   $s (maps to $a, staged under that sample)"
            continue
        fi
        src_fa="$YAHS_DIR/$s/yahs_scaffolds_final.fa"
        src_agp="$YAHS_DIR/$s/yahs_scaffolds_final.agp"
        if [[ ! -s "$src_fa" ]]; then
            echo "  MISSING $s: $src_fa" >&2
            continue
        fi
        cp -f "$src_fa" "$(scaf_fa "$a")"
        if [[ -s "$src_agp" ]]; then
            cp -f "$src_agp" "$(scaf_agp "$a")"
        else
            echo "  WARN   $s has no AGP; rebuilds for $a will have no base AGP" >&2
        fi
        rm -f "$(scaf_fa "$a").fai"
        samtools faidx "$(scaf_fa "$a")"
        printf '  staged %-24s -> %-26s %s scaffold(s)\n' "$s" "$a" \
               "$(wc -l < "$(scaf_fa "$a").fai" | tr -d ' ')"
        n=$((n + 1))
    done
    echo
    echo "Staged $n assembly/assemblies. Unexpected files in $SCAF_DIR:"
    for f in "$SCAF_DIR"/*; do
        [[ -e "$f" ]] || continue
        b=$(basename "$f"); keep=no
        for i in $(seq 1 "$(n_samples)"); do
            a=$(asm_name "$(sample_field "$i" 1)")
            [[ -n "$a" && "$b" == "${a}_yahs_scaffolds_final."* ]] && { keep=yes; break; }
        done
        [[ "$keep" == yes ]] || echo "  $b"
    done
    echo "(delete those: a stale copy under an old name is how the wrong assembly gets analysed)"
    exit 0
fi

# ----------------------------------------------------------- make table ------
if [[ "${1:-}" == "--make-table" ]]; then
    mkdir -p "$(dirname "$TABLE")"
    echo "Resolved paths:"
    echo "  scaffolds : $SCAF_DIR"
    echo "  references: $MAP_REF_IPO323"
    echo "              $MAP_REF_IR0126B"
    echo "  BAMs      : $MAP_OUT"
    echo "  table     : $TABLE"
    echo
    printf '# sample\ttarget\tfasta\treads\n' > "$TABLE"
    for i in $(seq 1 "$(n_samples)"); do
        s=$(sample_field "$i" 1)
        strain=$(sample_field "$i" 2)
        dc=$(sample_field "$i" 5)
        reads=$(reads_for "$s" "$dc")
        [[ -s "$reads" ]] || reads="UNRESOLVED"

        a=$(asm_name "$s")
        if [[ -n "$a" ]]; then
            fa=$(scaf_fa "$a")
            [[ -s "$fa" ]] || fa="UNRESOLVED"
            if own_asm "$s"; then
                printf '%s\tself\t%s\t%s\n' "$s" "$fa" "$reads" >> "$TABLE"
            else
                printf '%s\twtparent\t%s\t%s\n' "$s" "$fa" "$reads" >> "$TABLE"
                echo "NOTE: $s has no assembly of its own; mapped to $a as 'wtparent'" >&2
            fi
        else
            echo "NOTE: $s has no assembly; ref row only" >&2
        fi
        ref=$(map_ref_of "$strain")
        [[ -n "$ref" && -s "$ref" ]] || ref="UNRESOLVED"
        printf '%s\tref\t%s\t%s\n' "$s" "$ref" "$reads" >> "$TABLE"
    done
    if command -v column >/dev/null; then column -t -s$'\t' "$TABLE"; else cat "$TABLE"; fi
    echo
    grep -q UNRESOLVED "$TABLE" && echo "FIX the UNRESOLVED rows before submitting." >&2
    echo "Submit with: sbatch --array=1-$(grep -vc '^#' "$TABLE") $0"
    exit 0
fi

# ---- what each row is called, and whether it is already done ---------------
tag_for() {   # sample target fasta
    case "$2" in
        self)     echo "$1.self" ;;
        wtparent) echo "$1.vsWTparent" ;;
        ref)      echo "$1.vsREF_$(basename "$3" .fa)" ;;
        *)        return 1 ;;
    esac
}
row_done() {  # sample target fasta -> 0 if the BAM and its index are both there
    local tag; tag=$(tag_for "$1" "$2" "$3") || return 1
    [[ -s "$MAP_OUT/$tag.bam" && -s "$MAP_OUT/$tag.bam.bai" ]]
}

# --todo prints the row numbers still missing a BAM, as an sbatch --array list,
# so run_all.sh can skip a queue slot for work that is already on disk. Prints
# nothing when every row is done. FORCE=1 reports every row as outstanding.
if [[ "${1:-}" == "--todo" ]]; then
    [[ -s "$TABLE" ]] || { echo "missing $TABLE (run --make-table first)" >&2; exit 1; }
    n=0; todo=""
    while IFS=$'\t' read -r SAMPLE TARGET FASTA READS; do
        n=$((n + 1))
        if [[ -z "${FORCE:-}" ]] && row_done "$SAMPLE" "$TARGET" "$FASTA"; then continue; fi
        todo+="${todo:+,}$n"
    done < <(grep -v '^#' "$TABLE")
    cnt=0; [[ -n "$todo" ]] && cnt=$(tr ',' '\n' <<<"$todo" | wc -l | tr -d ' ')
    echo "$todo"
    echo "mapping: $cnt of $n rows to do" >&2
    exit 0
fi

# ------------------------------------------------------------- array task ----
ROW_ID="${SLURM_ARRAY_TASK_ID:-${1:-}}"
[[ -n "$ROW_ID" ]] || { echo "usage: $0 --stage | --make-table | <row>  (or sbatch --array=...)" >&2; exit 1; }
[[ -s "$TABLE" ]] || { echo "missing $TABLE (run --make-table first)" >&2; exit 1; }

row=$(grep -v '^#' "$TABLE" | sed -n "${ROW_ID}p")
[[ -n "$row" ]] || { echo "no row ${ROW_ID} in $TABLE" >&2; exit 1; }
IFS=$'\t' read -r SAMPLE TARGET FASTA READS <<< "$row"

TAG=$(tag_for "$SAMPLE" "$TARGET" "$FASTA") \
    || { echo "ERROR: unknown target '$TARGET' (self|wtparent|ref)" >&2; exit 1; }
for v in READS FASTA; do
    [[ "${!v}" != "UNRESOLVED" ]] || { echo "ERROR: $SAMPLE ($TARGET) has no $v" >&2; exit 1; }
done
[[ -s "$FASTA" ]] || { echo "ERROR: missing fasta $FASTA" >&2; exit 1; }
[[ -s "$READS" ]] || { echo "ERROR: missing reads $READS" >&2; exit 1; }

mkdir -p "$MAP_OUT" "$LOGS"
T=${SLURM_CPUS_PER_TASK:-8}
BAM="$MAP_OUT/${TAG}.bam"

echo "[$(date)] $SAMPLE -> $TARGET"
echo "  fasta: $FASTA"
echo "  reads: $READS"
echo "  bam  : $BAM"

command -v minimap2 >/dev/null 2>&1 || gdc_modules ${ALN_MODULES:-minimap2 samtools}
command -v samtools >/dev/null 2>&1 || gdc_modules samtools
minimap2 --version
samtools --version | head -1

# -x map-hifi, NOT map-pb: these are CCS/HiFi reads. map-pb is tuned for noisy
# CLR data and misaligns HiFi reads around repeats, which is where this looks.
if [[ -s "$BAM" && -s "$BAM.bai" ]]; then
    echo "  [SKIP] $BAM exists - delete it to re-map after the assembly changes"
else
    minimap2 -ax map-hifi -t "$T" "$FASTA" "$READS" 2> "$MAP_OUT/${TAG}.minimap2.log" \
      | samtools sort -@ "$T" -m 2G -T "$MAP_OUT/tmp_${TAG}" -o "$BAM.tmp.bam" -
    mv "$BAM.tmp.bam" "$BAM"
    samtools index -@ "$T" "$BAM"
fi
samtools flagstat -@ "$T" "$BAM" | head -5

echo "[$(date)] done: $BAM"