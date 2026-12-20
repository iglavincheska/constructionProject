# =============================================================================
# 00_config.sh  --  Hi-C matrix pipeline (1_hic), independent of 0_assemblies
# Sourced by every step. Only settings and helper functions; no side effects
# except creating output directories.
# =============================================================================

# ---- paths ------------------------------------------------------------------
WP3="${HIC_WP3:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis}"
HIC_SCRIPTS="${HIC_SCRIPTS:-${WP3}/1_hic/1_scripts}"
OUT="${HIC_OUT:-${WP3}/1_hic/2_results}"
SAMPLES_TSV="${HIC_SCRIPTS}/samples_hic.tsv"
RAW_DIR="${WP3}/0_raw_data"
ASM_DIR="${WP3}/0_assemblies/2_results/filtered"

REF_DIR="${OUT}/0_ref"          # per-sample symlinked assembly + bwa index + restriction sites
TRIM_DIR="${OUT}/1_trim"
MAP_DIR="${OUT}/2_map"
MAT_DIR="${OUT}/3_matrices"
QC_DIR="${OUT}/qc"
LOG_DIR="${OUT}/logs"
TASK_DIR="${OUT}/tasks"

# ---- software ---------------------------------------------------------------
GDC_STACK="/cluster/project/gdc/shared/stack/GDCstack.sh"
MODULES="bwa samtools trimmomatic"
# HiCExplorer conda env. Created by ensure_hic_env (called from submit_hic.sh)
# if it doesn't exist. Jobs use its bin dir directly: conda activate is
# unreliable in batch jobs.
HIC_ENV_PREFIX="/cluster/scratch/iglavinchesk/.conda/envs/hicexplorer"
HIC_ENV_BIN="${HIC_ENV_PREFIX}/bin"
HIC_ENV_SPEC="hicexplorer"       # pin a version here if you want, e.g. "hicexplorer=3.7.5"
CONDA_BASE=""                    # <-- leave empty to use `conda info --base`

# ---- trimming ---------------------------------------------------------------
TRIM_ADAPTERS=""                 # <-- path to TruSeq3-PE-2.fa; auto-detected if empty
TRIM_STEPS="SLIDINGWINDOW:4:20 MINLEN:50"

# ---- mapping / matrices -----------------------------------------------------
BWA_HIC_OPTS="-A1 -B4 -E50 -L0"  # HiCExplorer recommendation, mates mapped separately
BIN_SIZE=500
MERGE_BINS="1 3 5 10"                # extra matrices at BIN_SIZE x3, x10
MIN_MAPQ=15                      # hicBuildMatrix default


mkdir -p "$REF_DIR" "$TRIM_DIR" "$MAP_DIR" "$MAT_DIR" "$QC_DIR" "$LOG_DIR" "$TASK_DIR"

# =============================================================================
# helpers
# =============================================================================
die()  { echo "ERROR: $*" >&2; exit 1; }
need() { local f; for f in "$@"; do [[ -s "$f" ]] || die "missing or empty: $f"; done; }

load_env() {
    set +u
    source "$GDC_STACK"
    module load $MODULES
    set -u
    [[ -x "${HIC_ENV_BIN}/hicBuildMatrix" ]] || die "HiCExplorer env missing at ${HIC_ENV_PREFIX}; run submit_hic.sh (it creates the env) or bash -c 'source 00_config.sh; ensure_hic_env'"
    export PATH="${HIC_ENV_BIN}:${PATH}"
}

# Create the HiCExplorer env if missing. Run on the login node (submit_hic.sh
# does this), never inside array tasks, so parallel jobs can't race to build it.
ensure_hic_env() {
    if [[ -x "${HIC_ENV_BIN}/hicBuildMatrix" ]]; then
        echo "HiCExplorer env: ${HIC_ENV_PREFIX} ($("${HIC_ENV_BIN}/hicBuildMatrix" --version 2>&1))"
        return 0
    fi
    [[ -e "$HIC_ENV_PREFIX" ]] && die "${HIC_ENV_PREFIX} exists but has no hicBuildMatrix; remove it or fix it by hand"

    local base="${CONDA_BASE:-$(conda info --base 2>/dev/null || true)}"
    [[ -n "$base" && -f "$base/etc/profile.d/conda.sh" ]] || die "conda not found; set CONDA_BASE in 00_config.sh"

    echo "[$(date)] Creating HiCExplorer env at ${HIC_ENV_PREFIX} (takes a few minutes)"
    set +u; source "$base/etc/profile.d/conda.sh"; set -u
    local solver=conda
    command -v mamba >/dev/null 2>&1 && solver=mamba
    mkdir -p "$(dirname "$HIC_ENV_PREFIX")"
    "$solver" create -y -p "$HIC_ENV_PREFIX" \
        --override-channels -c conda-forge -c bioconda \
        $HIC_ENV_SPEC \
        || { rm -rf "$HIC_ENV_PREFIX"; die "env creation failed"; }

    [[ -x "${HIC_ENV_BIN}/hicBuildMatrix" ]] || die "env built but hicBuildMatrix missing"
    # Scratch is purged: keep a spec next to the scripts so the env can be rebuilt
    "$solver" env export -p "$HIC_ENV_PREFIX" > "${HIC_SCRIPTS}/hicexplorer_env.yml" 2>/dev/null || true
    echo "HiCExplorer env ready: $("${HIC_ENV_BIN}/hicBuildMatrix" --version 2>&1)"
}

# all sample names in table order
sample_list() { awk -F'\t' '$0 !~ /^#/ && NF {print $1}' "$SAMPLES_TSV"; }

# sample_field <sample> <column name>
sample_field() {
    local col
    case "$2" in
        strain) col=2;; genotype) col=3;; assembly) col=4;;
        hic_r1) col=5;; hic_r2) col=6;; enzymes) col=7;;
        *) die "unknown column: $2";;
    esac
    local v n
    n=$(awk -F'\t' -v s="$1" '$0 !~ /^#/ && $1==s' "$SAMPLES_TSV" | wc -l)
    [[ "$n" -eq 1 ]] || die "sample $1 found $n times in $SAMPLES_TSV"
    v=$(awk -F'\t' -v s="$1" -v c="$col" '$0 !~ /^#/ && $1==s {print $c}' "$SAMPLES_TSV")
    [[ -n "$v" ]] || die "empty $2 for $1"
    echo "$v"
}

# resolve a fastq path from the table (relative -> RAW_DIR; .fq listed but .fq.gz present)
resolve_fq() {
    local p="$1"
    [[ "$p" == /* ]] || p="${RAW_DIR}/${p}"
    [[ -f "$p" ]] || { [[ -f "${p}.gz" ]] && p="${p}.gz"; }
    [[ -f "$p" ]] || die "fastq not found: $1 (resolved: $p)"
    echo "$p"
}

# lib_fastq <sample> <1|2> <lib index from 0>
lib_fastq() {
    local -a arr
    IFS=',' read -r -a arr <<< "$(sample_field "$1" "hic_r$2")"
    resolve_fq "${arr[$3]}"
}

n_libs() {
    local -a a b
    IFS=',' read -r -a a <<< "$(sample_field "$1" hic_r1)"
    IFS=',' read -r -a b <<< "$(sample_field "$1" hic_r2)"
    [[ ${#a[@]} -eq ${#b[@]} ]] || die "$1: ${#a[@]} R1 vs ${#b[@]} R2 libraries"
    echo "${#a[@]}"
}

assembly_of() {
    local a; a=$(sample_field "$1" assembly)
    [[ "$a" == /* ]] || a="${ASM_DIR}/${a}"
    [[ -s "$a" ]] || die "assembly for $1 not found: $a"
    echo "$a"
}

# per-sample reference path (symlink into REF_DIR)
ref_of() { echo "${REF_DIR}/$1/$(basename "$(assembly_of "$1")")"; }

# Dangling sequence = part of the site downstream of the cut. Add enzymes here.
dangling_for() {
    case "$1" in
        GATC)   echo "GATC" ;;  # DpnII/MboI ^GATC
        CTNAG)  echo "TNAG" ;;  # DdeI       C^TNAG
        GANTC)  echo "ANTC" ;;  # HinfI      G^ANTC
        TTAA)   echo "TAA"  ;;  # MseI       T^TAA
        AAGCTT) echo "AGCT" ;;  # HindIII    A^AGCTT
        *) die "no dangling sequence defined for enzyme $1" ;;
    esac
}

# Task lists: one line per array task. Written by submit_hic.sh.
#   trim.tsv   sample  lib
#   map.tsv    sample  lib  mate
#   matrix.tsv sample  lib
#   sum.tsv    sample
make_tasklists() {
    local s k m n
    : > "$TASK_DIR/trim.tsv"; : > "$TASK_DIR/map.tsv"; : > "$TASK_DIR/matrix.tsv"; : > "$TASK_DIR/sum.tsv"
    for s in $(sample_list); do
        assembly_of "$s" >/dev/null
        n=$(n_libs "$s")
        for (( k=0; k<n; k++ )); do
            printf '%s\t%s\n' "$s" "$k" >> "$TASK_DIR/trim.tsv"
            for m in 1 2; do printf '%s\t%s\t%s\n' "$s" "$k" "$m" >> "$TASK_DIR/map.tsv"; done
            printf '%s\t%s\n' "$s" "$k" >> "$TASK_DIR/matrix.tsv"
        done
        printf '%s\n' "$s" >> "$TASK_DIR/sum.tsv"
    done
}

# standard file names, shared by all steps
trim_fq()   { echo "${TRIM_DIR}/$1/lib$2_R$3P.fq.gz"; }        # sample lib mate
lib_bam()   { echo "${MAP_DIR}/$1/$1_lib$2_R$3.bam"; }         # sample lib mate
lib_h5()    { echo "${MAT_DIR}/$1/lib$2/$1_lib$2_bin$3kb.h5"; } # sample lib kb
sample_h5() { echo "${MAT_DIR}/$1/$1_bin$2kb.h5"; }            # sample kb

# pick_task <list> <index from 1>  -> prints the line
pick_task() {
    local line
    line=$(sed -n "${2}p" "$TASK_DIR/$1.tsv")
    [[ -n "$line" ]] || die "no task $2 in $TASK_DIR/$1.tsv"
    echo "$line"
}