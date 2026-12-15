#!/bin/bash
# =============================================================================
# Create concatenated references for RagTag scaffolding
# Each strain reference gets the IPO323 mito appended
# if it doesn't already have a mito chromosome
#
# Run ONCE before submitting run_cleanup_scaffold_array.sh
# Usage: bash make_references.sh
# =============================================================================

set -eo pipefail

REF_DIR="/cluster/scratch/iglavinchesk/2_RNAseq/2_reference_genomes/assemblies"
MITO_DIR="/cluster/scratch/iglavinchesk/2_RNAseq/2_reference_genomes/mito"
OUT_DIR="/cluster/scratch/iglavinchesk/2_RNAseq/2_reference_genomes/assemblies_with_mito"

MITO_FA="${MITO_DIR}/IPO323_mito.fa"

mkdir -p "$OUT_DIR"

# Sanity check
if [[ ! -f "$MITO_FA" ]]; then
    echo "ERROR: IPO323 mito reference not found: $MITO_FA"
    exit 1
fi

MITO_NAME=$(grep '^>' "$MITO_FA" | head -1 | sed 's/>//; s/ .*//')
echo "IPO323 mito sequence name: $MITO_NAME"
echo "Output directory: $OUT_DIR"
echo ""

# Process each strain reference
declare -A STRAIN_REFS
STRAIN_REFS["ST99CH_3D7"]="ST99CH_3D7.fa"
STRAIN_REFS["IPO323"]="IPO323_nomt_no18.fa"
STRAIN_REFS["IR01_26b"]="IR01_26b.fa"
STRAIN_REFS["IR01_48b"]="IR01_48b.fa"
STRAIN_REFS["IR01_83b"]="IR01_83b.fa"
STRAIN_REFS["ISY92"]="ISY92.fa"
STRAIN_REFS["I93"]="I93.fa"
STRAIN_REFS["OregS90"]="OregS90.fa"

for strain in "${!STRAIN_REFS[@]}"; do
    ref_file="${STRAIN_REFS[$strain]}"
    ref_path="${REF_DIR}/${ref_file}"
    out_path="${OUT_DIR}/${ref_file}"

    if [[ ! -f "$ref_path" ]]; then
        echo "  SKIP: $ref_file not found"
        continue
    fi

    if [[ -f "$out_path" ]]; then
        echo "  SKIP: $out_path already exists"
        continue
    fi

    # Check if reference already has a mito chromosome
    if grep -q '^>mt' "$ref_path" 2>/dev/null || \
       grep -q '^>MT' "$ref_path" 2>/dev/null; then
        echo "  $ref_file — already has mito chromosome, copying as-is"
        cp "$ref_path" "$out_path"
    else
        echo "  $ref_file — appending IPO323 mito ($MITO_NAME)"
        cat "$ref_path" "$MITO_FA" > "$out_path"
    fi

    # Index the combined reference
    samtools faidx "$out_path"
    echo "    → ${out_path} ($(grep -c '^>' "$out_path") sequences)"
done

echo ""
echo "Done. Combined references in: $OUT_DIR"
echo ""
echo "Verify:"
for f in "$OUT_DIR"/*.fa; do
    echo "  $(basename $f): $(grep -c '^>' "$f") sequences, mito=$(grep -c '^>mt' "$f" || echo 0)"
done