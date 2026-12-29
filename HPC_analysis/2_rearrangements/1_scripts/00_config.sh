#!/usr/bin/env bash
#
# 00_config.sh - paths and settings for the 3_rearrangements analysis.
# Sourced by every numbered script here. Edit the paths, not the scripts.
#
# shellcheck disable=SC2034

BASE="${BASE:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis}"

# --- inputs ---------------------------------------------------------------
# Samples table. Needs a first column of sample names; an 'assembly' column is
# used if present, otherwise <sample>.final.fa is assumed.
#
# ADD A 'parent' COLUMN. Without it the parent is guessed from the sample name
# and the dim2 lines fall back to the WT parent, which reports every
# dim2-inherited event as novel. 02_breakpoints.sh --parents shows what it
# resolved and marks the fallback.
REARR_SAMPLE_TABLE="${REARR_SAMPLE_TABLE:-$BASE/1_hic/1_scripts/samples_hic.tsv}"

# Curated assemblies, i.e. the output of 11_finalize_assemblies.sh. These must
# be the curated ones: the pre-curation assemblies carry the fake-linker
# artifacts, which are 140 kb and 147 kb and so land above MIN_SIZE.
ASM_DIR="${ASM_DIR:-$BASE/0_assemblies/2_results/10_final}"

# Published references, used only for the parents themselves.
REF_DIR="${REF_DIR:-$BASE/2_rearrangements/0_data/references}"

# Reads mapped to each sample's OWN assembly: <sample>.bam, as produced by
# 18_check_final.sh. 04_support.sh reads these.
BAM_DIR="${BAM_DIR:-$BASE/0_assemblies/2_results/11_final_check}"
BAM_SUFFIX="${BAM_SUFFIX:-.final.bam}"

# The SAME reads mapped to the REFERENCE, from 12_mapping_references.sh.
# 03_depth.sh needs this for two things the self mapping cannot do:
#   - a chromosome missing from the sample's own assembly has no sequence to
#     carry depth, so only the reference mapping can show it is absent
#   - collapsed vs expanded duplications need both mappings
# Leave unset and 03_depth.sh still runs, but says what it could not decide.
REF_BAM_DIR="${REF_BAM_DIR:-$BASE/0_assemblies/2_results/04_mapping}"

# --- Hi-C (05_hic.sh) -----------------------------------------------------
# Matrices of each sample's reads mapped to its PARENT assembly. The events
# table is in parent coordinates, so a 2self matrix cannot answer the
# question - in the sample's own assembly the two sides of a junction are
# adjacent and always in contact.
HIC_PARENT_MATRIX_DIR="${HIC_PARENT_MATRIX_DIR:-$BASE/1_hic/2_results2parent/3_matrices}"
HIC_MATRIX_PATTERNS="${HIC_MATRIX_PATTERNS:-%s/%s_bin5kb.h5 %s/%s_bin10kb.h5 %s/%s_bin1kb.h5}"
# Tried in order, first match wins. %s is the sample name.
HIC_WINDOW="${HIC_WINDOW:-20000}"      # bp either side of each breakpoint
HIC_SAMPLES="${HIC_SAMPLES:-50}"       # random pairs for the expected value
HIC_MIN_ENRICH="${HIC_MIN_ENRICH:-2.0}"

# --- depth (03_depth.sh) --------------------------------------------------
BIN_SIZE="${BIN_SIZE:-1000}"
DEPTH_MAPQ="${DEPTH_MAPQ:-1}"
DUP_RATIO="${DUP_RATIO:-1.8}"
ZERO_FRAC="${ZERO_FRAC:-0.80}"    # bins at zero before a chromosome is LOST
LOW_RATIO="${LOW_RATIO:-0.60}"
HIGH_RATIO="${HIGH_RATIO:-1.60}"

# --- outputs --------------------------------------------------------------
RESULTS_DIR="${RESULTS_DIR:-$BASE/2_rearrangements/2_results}"
REARR_OUT="${REARR_OUT:-$RESULTS_DIR}"
HELPERS="${HELPERS:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/helpers}"

# --- calling --------------------------------------------------------------
MIN_SIZE="${MIN_SIZE:-20000}"      # flagged for manual review at or above this
REPORT_MIN="${REPORT_MIN:-1000}"   # not reported at all below this
PRESET="${PRESET:-asm5}"           # asm20 if comparing IPO323 to IR0126B

# --- read support ---------------------------------------------------------
MIN_FLANK="${MIN_FLANK:-500}"      # bp a read must cover either side
FLANK_FLOOR="${FLANK_FLOOR:-100}"  # below this a position is 'terminal', not 0
MIN_MAPQ="${MIN_MAPQ:-1}"          # MAPQ 0 is counted but reported separately

# --- tools ----------------------------------------------------------------
# Euler/GDC: the stack has to be sourced before module load works, and the
# conda env supplies python with numpy for the helper scripts.
GDC_STACK="${GDC_STACK:-/cluster/project/gdc/shared/stack/GDCstack.sh}"
# Space-separated. Add svim-asm here if a step needs it.
REARR_MODULES="${REARR_MODULES:-minimap2 samtools}"
# Set to "" to skip conda entirely.
REARR_CONDA_ENV="${REARR_CONDA_ENV:-WP3}"

# Called by each step's array task, not at submit time. Safe to call twice.
load_tools() {
    [[ -n "${REARR_TOOLS_LOADED:-}" ]] && return 0
    # The stack and conda init scripts are not written for set -eu.
    set +eu
    if [[ -f "$GDC_STACK" ]]; then
        # shellcheck disable=SC1090
        source "$GDC_STACK"
    fi
    if command -v module >/dev/null 2>&1 && [[ -n "$REARR_MODULES" ]]; then
        module load $REARR_MODULES
    fi
    if [[ -n "$REARR_CONDA_ENV" ]]; then
        # In a SLURM job ~/.bashrc is not sourced, so conda is usually not on
        # PATH even when it works interactively. Try the hook, then fall back
        # to finding the env's python directly.
        if ! command -v conda >/dev/null 2>&1; then
            for c in "${CONDA_BASE:-}" "${CONDA_EXE%/bin/conda}" \
                     "$HOME/miniconda3" "$HOME/anaconda3" "$HOME/.conda" \
                     "/cluster/scratch/${USER:-nobody}/.conda"; do
                [[ -n "$c" && -f "$c/etc/profile.d/conda.sh" ]] && {
                    source "$c/etc/profile.d/conda.sh"; break; }
            done
        fi
        if command -v conda >/dev/null 2>&1; then
            cbase=$(conda info --base 2>/dev/null)
            [[ -n "$cbase" && -f "$cbase/etc/profile.d/conda.sh" ]] &&
                source "$cbase/etc/profile.d/conda.sh"
            conda activate "$REARR_CONDA_ENV" 2>/dev/null
        fi
    fi
    set -eu

    # The helpers need numpy. "python3 exists" is not the test - the stack's
    # python has no numpy, and a failed conda activate leaves it on PATH.
    if [[ -z "${PY_BIN:-}" ]] || ! "$PY_BIN" -c 'import numpy' 2>/dev/null; then
        PY_BIN=""
        for cand in python3 \
            "${CONDA_PREFIX:-}/bin/python3" \
            "$HOME/.conda/envs/$REARR_CONDA_ENV/bin/python3" \
            "/cluster/scratch/${USER:-nobody}/.conda/envs/$REARR_CONDA_ENV/bin/python3" \
            "$HOME/miniconda3/envs/$REARR_CONDA_ENV/bin/python3" \
            "$HOME/anaconda3/envs/$REARR_CONDA_ENV/bin/python3"; do
            [[ -n "$cand" ]] || continue
            if command -v "$cand" >/dev/null 2>&1 \
               && "$cand" -c 'import numpy' 2>/dev/null; then
                PY_BIN=$(command -v "$cand"); break
            fi
        done
        # nothing with numpy: keep a working interpreter so the steps that do
        # not need it still run, and say so
        [[ -n "$PY_BIN" ]] || PY_BIN=$(command -v python3 || true)
    fi
    export PY_BIN
    REARR_TOOLS_LOADED=1
    local report=""
    for t in minimap2 samtools; do
        if command -v "$t" >/dev/null 2>&1; then
            report+=" $t"
        else
            report+=" $t=MISSING"
        fi
    done
    echo "tools:$report"
    if [[ -z "$PY_BIN" ]]; then
        echo "  python  : MISSING" >&2
    elif "$PY_BIN" -c 'import numpy' 2>/dev/null; then
        echo "  python  : $PY_BIN (numpy ok)"
    else
        echo "  python  : $PY_BIN - NO NUMPY." >&2
        echo "            coverage_bins.py and chrom_depth.py will fail." >&2
        echo "            Set PY_BIN=<env>/bin/python3, or CONDA_BASE=<conda root>" >&2
        echo "            so 'conda activate $REARR_CONDA_ENV' works in the job." >&2
    fi
}

# --- SLURM ----------------------------------------------------------------
THREADS="${THREADS:-2}"
TIME="${TIME:-00:10:00}"
MEM_PER_CPU="${MEM_PER_CPU:-1G}"