# =============================================================================
# Hi-C raw-data staging  --  add to 00_config.sh
# =============================================================================
# Copies a FASTQ to scratch if it is not already there, verifies the gzip
# stream, and echoes the path to use from then on. Files already under
# /cluster/scratch are passed through untouched.
#
# Concurrency-safe: the copy is written to a .tmp name under an flock and
# moved into place atomically, so a parallel array task never sees a
# half-written file and never starts a second copy of the same file.
#
# Integrity: gzip -t runs on the staged copy BEFORE it is moved into place.
# A file that fails is deleted, so a truncated delivery can never be promoted
# to a usable staged path. This is the check that would have caught
# ESM004361_hic_r1.fastq.gz before it cost two hours of bwa time.

HIC_STAGE_DIR="${HIC_STAGE_DIR:-/cluster/scratch/$USER/WP3/HPC_analysis/0_raw_data}"

# Set to 1 to also gzip -t files that already live on scratch (once each;
# a .verified marker means later runs skip the check).
HIC_VERIFY_SCRATCH="${HIC_VERIFY_SCRATCH:-0}"

stage_to_scratch() {
    local src="$1" dest lock

    [[ -f "$src" ]] || { echo "ERROR: missing source: $src" >&2; return 1; }

    # ---- already on scratch -------------------------------------------------
    if [[ "$src" == /cluster/scratch/* ]]; then
        if [[ "$HIC_VERIFY_SCRATCH" == 1 && ! -e "$src.verified" ]]; then
            gzip -t "$src" 2>/dev/null || {
                echo "ERROR: $src fails gzip -t (truncated or corrupt)" >&2; return 1; }
            touch "$src.verified" 2>/dev/null || true
        fi
        echo "$src"
        return 0
    fi

    # ---- stage --------------------------------------------------------------
    # Mirror the full source path under the staging dir. Verbose, but two
    # libraries with the same basename in different delivery dirs can never
    # overwrite each other.
    dest="$HIC_STAGE_DIR/${src#/}"
    mkdir -p "$(dirname "$dest")"
    lock="$dest.lock"

    (
        flock -x 200
        if [[ ! -s "$dest" ]]; then
            echo "  [stage] $(basename "$src") -> scratch" >&2
            rsync -a --inplace "$src" "$dest.tmp" || { rm -f "$dest.tmp"; exit 1; }
            if ! gzip -t "$dest.tmp" 2>/dev/null; then
                echo "ERROR: staged copy of $src fails gzip -t" >&2
                rm -f "$dest.tmp"; exit 1
            fi
            mv "$dest.tmp" "$dest"
        fi
    ) 200>"$lock" || return 1

    echo "$dest"
}