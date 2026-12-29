#!/bin/bash
# =============================================================================
# 00 - Environment: verify, or rebuild from scratch
#
#   Single source of truth for what the check phase needs. Two uses:
#
#     --check     (default) verify everything and report what is missing.
#                 Fast, read-only, safe anywhere. run_all.sh calls this once
#                 before submitting, so a missing dependency costs seconds
#                 instead of 18 array tasks that each die on import.
#     --install   create the conda env if absent, or add what is missing to
#                 the existing one. Run this ON THE LOGIN NODE, once.
#     --export    write environment.yml from the env as it currently is.
#
#   RUN --install ONCE, NEVER FROM AN ARRAY TASK. Concurrent conda/mamba
#   writes into one prefix corrupt it. The array scripts only ever verify and
#   fail with a pointer back here, which is why they must not install.
#
#   The pipeline's own helpers need python + pysam + numpy. svim-asm pulls
#   scipy, matplotlib and edlib. minimap2 and samtools normally come from
#   GDCstack (gdc_modules) rather than conda, so they are checked but not
#   installed unless --with-aligners is given.
#
# Usage:
#   bash 00_setup_env.sh                      # verify
#   bash 00_setup_env.sh --install            # create or repair WP3
#   bash 00_setup_env.sh --install --with-aligners
#   bash 00_setup_env.sh --export             # refresh environment.yml
# =============================================================================
set -uo pipefail

_self_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
case "$_self_dir" in /var/spool/*|/tmp/slurmd*) _self_dir="" ;; esac
SCRIPTS="${SCRIPTS:-${_self_dir:-/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts}}"
[[ -s "$SCRIPTS/00_config.sh" ]] && source "$SCRIPTS/00_config.sh"

# ---- keep every cache and build tree off $HOME -----------------------------
# $HOME on Euler is quota-limited and small. pip's wheel cache, pip's build
# tree (TMPDIR) and conda's package cache all default to $HOME and will fail
# mid-install with "Disk quota exceeded", after downloading everything. edlib
# in particular has no wheel for recent pythons and compiles from source, so
# TMPDIR matters as much as the cache.
SCRATCH="${SCRATCH:-/cluster/scratch/$USER}"
if [[ -d "$SCRATCH" ]]; then
    export PIP_CACHE_DIR="${PIP_CACHE_DIR:-$SCRATCH/.cache/pip}"
    # Keep TMPDIR only when it is already a per-job scratch path (SLURM sets
    # one on compute nodes). A login node's /tmp is small and shared, and an
    # unset or $HOME-based TMPDIR is where a source build dies.
    case "${TMPDIR:-}" in
        /scratch/*|/cluster/scratch/*|*/slurmd/*|/var/tmp/slurm*) ;;
        *) export TMPDIR="$SCRATCH/tmp" ;;
    esac
    export CONDA_PKGS_DIRS="${CONDA_PKGS_DIRS:-$SCRATCH/.conda/pkgs}"
    mkdir -p "$PIP_CACHE_DIR" "$TMPDIR" "$CONDA_PKGS_DIRS" 2>/dev/null || true
fi

ENV_NAME="${SPAN_ENV:-WP3}"
ENV_YML="${ENV_YML:-$SCRIPTS/environment.yml}"
PY_BIN="${PY_BIN:-python}"

# What the pipeline actually uses. Keep this list in step with the helpers.
PY_IMPORTS=(pysam numpy)                       # our own helpers
PY_IMPORTS_SVIM=(scipy matplotlib edlib)       # svim-asm's deps (edlib compiles from source unless taken from conda-forge)
CMDS=(svim-asm)                                # conda-installed executables
CMDS_MODULE=(minimap2 samtools)                # normally from GDCstack
CONDA_PKGS=(python pysam numpy scipy matplotlib edlib svim-asm)
# Installed from conda-forge ahead of any pip step: edlib ships no wheel for
# recent pythons (3.13/3.14), so pip compiles it from source, which is what
# fails on a quota-limited $HOME or a small /tmp. The conda-forge build is a
# binary and sidesteps the compile entirely.
CONDA_PKGS_NOWHEEL=(edlib)
CONDA_PKGS_ALN=(minimap2 samtools)

MODE=check
WITH_ALN=""
for a in "$@"; do
    case "$a" in
        --check)          MODE=check ;;
        --install)        MODE=install ;;
        --export)         MODE=export ;;
        --with-aligners)  WITH_ALN=yes ;;
        -h|--help)        sed -n '2,33p' "$0"; exit 0 ;;
        *) echo "unknown option: $a" >&2; exit 2 ;;
    esac
done

have_conda() { command -v conda >/dev/null 2>&1; }
activate_env() {
    have_conda || return 1
    set +u; source "$(conda info --base)/etc/profile.d/conda.sh" 2>/dev/null || { set -u; return 1; }
    conda activate "$ENV_NAME" 2>/dev/null || { set -u; return 1; }
    set -u; return 0
}
env_exists() { have_conda && conda env list 2>/dev/null | awk '{print $1}' | grep -qx "$ENV_NAME"; }
# mamba where available: solving this env with classic conda is slow enough
# that people kill it halfway, which is its own kind of broken.
solver() { if command -v mamba >/dev/null 2>&1; then echo mamba; else echo conda; fi; }

# ---------------------------------------------------------------- check -----
run_check() {
    local missing_py=() missing_cmd=() missing_mod=() rc=0
    echo "environment: $ENV_NAME"
    for v in PIP_CACHE_DIR TMPDIR CONDA_PKGS_DIRS; do
        local val="${!v:-(unset)}"
        case "$val" in
            "$HOME"/*) echo "  [WARN] $v is under \$HOME ($val) - installs will hit the quota" ;;
            "(unset)") echo "  [WARN] $v unset; it will default under \$HOME" ;;
            *)         echo "  $v=$val" ;;
        esac
    done
    if ! have_conda; then
        echo "  [WARN] conda not on PATH; checking whatever python is current"
    elif env_exists; then
        activate_env && echo "  conda env found and activated" \
                     || { echo "  [FAIL] conda env '$ENV_NAME' exists but will not activate"; rc=1; }
    else
        echo "  [FAIL] conda env '$ENV_NAME' does not exist"
        rc=1
    fi

    local py; py=$(command -v "$PY_BIN" || command -v python3 || true)
    if [[ -z "$py" ]]; then
        echo "  [FAIL] no python interpreter ($PY_BIN)"
        rc=1
    else
        echo "  python: $py ($("$py" -c 'import sys; print(sys.version.split()[0])' 2>/dev/null))"
        for m in "${PY_IMPORTS[@]}" "${PY_IMPORTS_SVIM[@]}"; do
            "$py" -c "import $m" 2>/dev/null || missing_py+=("$m")
        done
    fi
    for c in "${CMDS[@]}"; do
        if command -v "$c" >/dev/null 2>&1; then
            # An executable found outside the env prefix is a trap: it works
            # today and vanishes or diverges when the env is rebuilt.
            local w; w=$(command -v "$c")
            case "$w" in
                *"/envs/$ENV_NAME/"*) echo "  $c: $w" ;;
                *) echo "  [WARN] $c resolves OUTSIDE '$ENV_NAME': $w" ;;
            esac
        else
            missing_cmd+=("$c")
        fi
    done
    for c in "${CMDS_MODULE[@]}"; do command -v "$c" >/dev/null 2>&1 || missing_mod+=("$c"); done

    echo
    if ((${#missing_py[@]})); then echo "  MISSING python modules : ${missing_py[*]}"; rc=1; fi
    if ((${#missing_cmd[@]})); then echo "  MISSING executables    : ${missing_cmd[*]}"; rc=1; fi
    if ((${#missing_mod[@]})); then
        # Not a failure on its own: the array scripts call gdc_modules for these.
        echo "  not on PATH here (expected, loaded per job via gdc_modules): ${missing_mod[*]}"
    fi

    if ((rc)); then
        echo
        echo "To repair, on the LOGIN NODE:"
        echo "    bash $SCRIPTS/00_setup_env.sh --install"
    else
        echo "  all pipeline dependencies present."
    fi
    return $rc
}

# -------------------------------------------------------------- install -----
run_install() {
    # This guard comes first: it holds whether or not conda is on PATH, and is
    # the one failure that can damage an existing env rather than just stop.
    [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]] || {
        echo "ERROR: refusing to install from inside an array task. Concurrent" >&2
        echo "       conda writes into one prefix corrupt it. Run this once on" >&2
        echo "       the login node instead." >&2; exit 1; }
    have_conda || { echo "ERROR: conda not on PATH; load it first (e.g. module load miniconda or eth_proxy)" >&2; exit 1; }

    local S pkgs=("${CONDA_PKGS[@]}")
    [[ -n "$WITH_ALN" ]] && pkgs+=("${CONDA_PKGS_ALN[@]}")
    S=$(solver)
    echo "solver: $S"
    echo "packages: ${pkgs[*]}"

    if env_exists; then
        echo "env '$ENV_NAME' exists; installing anything missing into it"
        "$S" install -y -n "$ENV_NAME" -c conda-forge -c bioconda "${pkgs[@]}"
    elif [[ -s "$ENV_YML" ]]; then
        echo "creating '$ENV_NAME' from $ENV_YML"
        "$S" env create -n "$ENV_NAME" -f "$ENV_YML"
    else
        echo "creating '$ENV_NAME' from the package list"
        "$S" create -y -n "$ENV_NAME" -c conda-forge -c bioconda "${pkgs[@]}"
    fi

    # bioconda occasionally lags for svim-asm on a given platform; it is pure
    # python, so pip into the same env is a sound fallback rather than a bodge.
    if ! activate_env || ! command -v svim-asm >/dev/null 2>&1; then
        echo
        echo "svim-asm not resolved by $S; falling back to pip inside '$ENV_NAME'"
        # Binary deps from conda-forge first, so pip has nothing to compile.
        echo "  taking ${CONDA_PKGS_NOWHEEL[*]} from conda-forge first (no source build)"
        "$S" install -y -n "$ENV_NAME" -c conda-forge "${CONDA_PKGS_NOWHEEL[@]}"
        # python -m pip, not bare pip: bare pip resolves through PATH and can be
        # base's, which installs into the wrong prefix and still "succeeds".
        # Never --user either: that lands in ~/.local and shadows the env copy
        # from every other env on the account.
        "$S" install -y -n "$ENV_NAME" -c conda-forge pip
        conda run -n "$ENV_NAME" python -m pip install svim-asm \
            --cache-dir "${PIP_CACHE_DIR:-$SCRATCH/.cache/pip}"
        if activate_env; then
            local got; got=$(command -v svim-asm || true)
            case "$got" in
                *"/envs/$ENV_NAME/"*) echo "  installed: $got" ;;
                "") echo "  [FAIL] svim-asm still not on PATH after pip" >&2 ;;
                *)  echo "  [FAIL] svim-asm resolved outside the env: $got" >&2
                    echo "         something installed it to base or ~/.local" >&2 ;;
            esac
        fi
    fi

    echo
    run_check || { echo; echo "Still incomplete after install - see above." >&2; exit 1; }
    run_export
}

# --------------------------------------------------------------- export -----
run_export() {
    have_conda || { echo "ERROR: conda not on PATH" >&2; exit 1; }
    env_exists  || { echo "ERROR: env '$ENV_NAME' does not exist yet" >&2; exit 1; }
    # --from-history keeps what was actually asked for rather than pinning the
    # whole solved tree to this platform, so the file still solves elsewhere.
    conda env export -n "$ENV_NAME" --from-history > "$ENV_YML.tmp" \
        && mv "$ENV_YML.tmp" "$ENV_YML" \
        && echo "wrote $ENV_YML"
}

case "$MODE" in
    check)   run_check ;;
    install) run_install ;;
    export)  run_export ;;
esac