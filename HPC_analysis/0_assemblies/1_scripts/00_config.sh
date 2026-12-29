#!/bin/bash
# =============================================================================
# 00_config.sh - shared paths, tool modules and sample-table helpers.
# Sourced by every step. Edit samples.tsv (not this file) to add/remove samples.
# =============================================================================

# ---- paths ------------------------------------------------------------------
BASE=/cluster/scratch/iglavinchesk/WP3/HPC_analysis # should point to HPC_analysis directory
P=${BASE}/0_assemblies/1_scripts
SAMPLES_TSV=$P/samples.tsv
PACBIO_DIR=$BASE/0_assemblies/0_data/pacbio    # *_clean.tar archives (col 4 in samples.tsv is relative to this)
HIC_RAW_DIR=$BASE/0_raw_data                   # new Hi-C deliveries (relative paths in col 6/7)
WORK=$BASE/0_assemblies/2_results
READS_DIR=$WORK/01_reads                       # <s>.ccs.merged.fastq.gz, <s>.decontam.fastq.gz
HIFIASM_DIR=$WORK/02_hifiasm                   # <s>/<s>.p_ctg.fa
YAHS_DIR=$WORK/03_yahs                         # <s>/yahs_scaffolds_final.fa
LOGS=$WORK/logs

# ---- helpers ----------------------------------------------------------------
for f in "$P"/helpers/*.sh; do
    [[ -r "$f" ]] && source "$f"
done
# ---- references -------------------------------------------------------------
REF_DIR=/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/0_data/references
MITO_REF=${REF_DIR}/IPO323_mito.fa
ref_of() {   # strain -> reference FASTA
    case "$1" in
        IPO323)  echo "$REF_DIR/IPO323.fa" ;;
        IR0126B) echo "$REF_DIR/IR0126B_wchr22_+mt.fa" ;;
        *) echo "ERROR: no reference for strain '$1'" >&2; return 1 ;;
    esac
}

# ---- decontamination (step 03; samples with decontam=yes in samples.tsv) -----
# Target = the sample's own strain reference (ref_of <strain>)
DECONTAM_CONTAM=IPO323
DECONTAM_MIN_MAPQ=20
DECONTAM_MARGIN=10

# ---- tool options -----------------------------------------------------------
# -l0 disables hifiasm's duplicate purging. Z. tritici is haploid, so there are no
# haplotigs to purge, and purging can drop real duplicated/accessory sequence.
HIFIASM_OPTS="-l0"
YAHS_OPTS=""                  # extra YaHS options (mapping-quality filter -q is 10 by default)
PY_BIN="${SPAN_PY:-/cluster/scratch/iglavinchesk/.conda/envs/WP3/bin/python3}" ## With the cluster I have to specify environment python, otherwise it defaults to base.
# ---- modules ----------------------------------------------------------------

## OBVIOUSLY, this is made to run on a specific cluster with pre-loaded packages.
## Here using Euler ETH cluster, with GDC (Genetic Diversity Center) support. 
## If need to reuse you can also point to environment with required packages.

GDC_STACK=/cluster/project/gdc/shared/stack/GDCstack.sh
SPAN_ENV=WP3
HIFIASM_MODULE=hifiasm/0.25.0
YAHS_MODULE=yahs/1.2.2
QC_MODULES=fastqc/0.12.1
gdc_modules() {   # gdc_modules mod1 mod2 ...
    set +u; source "$GDC_STACK"; module load "$@"; set -u
}

# ---- sample table helpers ---------------------------------------------------
# samples.tsv columns (tab-separated; lines starting with # are ignored):
#  1 sample  2 strain  3 genotype  4 pacbio_tars (comma-sep)  5 decontam (yes/no)
#  6 hic_r1 (comma-sep or -)  7 hic_r2 (same order)  8 hic_enzyme (- = none)
# Index = 1-based row number among data lines = SLURM array task id.
sample_rows()  { awk -F'\t' '!/^#/ && NF' "$SAMPLES_TSV"; }
sample_field() { sample_rows | awk -F'\t' -v i="$1" -v c="$2" 'NR==i{print $c}'; }
n_samples()    { sample_rows | wc -l; }
all_indices()      { echo "1-$(n_samples)"; }
decontam_indices() { sample_rows | awk -F'\t' '$5=="yes"{printf "%s%d", (n++?",":""), NR}'; }
hic_indices()      { sample_rows | awk -F'\t' '$6!="-" && $6!=""{printf "%s%d", (n++?",":""), NR}'; }
abs_hic() {        # relative Hi-C path -> absolute (absolute paths pass through)
    [[ "$1" == /* ]] && echo "$1" || echo "$HIC_RAW_DIR/$1"
}
# reads hifiasm should use: decontaminated FASTQ if decontam=yes, else the merged FASTQ
reads_for() {
    local s="$1" dc="$2"
    if [[ "$dc" == yes ]]; then echo "$READS_DIR/$s.decontam.fastq.gz"
    else echo "$READS_DIR/$s.ccs.merged.fastq.gz"; fi
}

mkdir -p "$READS_DIR" "$HIFIASM_DIR" "$YAHS_DIR" "$LOGS"
