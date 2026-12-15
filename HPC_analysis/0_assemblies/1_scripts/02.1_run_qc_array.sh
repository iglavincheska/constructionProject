#!/bin/bash
# =============================================================================
# SLURM array job: Assembly QC — compleasm (BUSCO) + assembly-stats
# Runs on ragtag scaffolded assemblies produced by run_assembly_array.sh
# Submit AFTER assembly array completes:
#   sbatch --dependency=afterok:<ASSEMBLY_JOBID> run_qc_array.sh
# =============================================================================

#SBATCH --job-name=assembly_qc
#SBATCH --array=0-71%10
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=2G
#SBATCH --time=2:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/3_PacBio/logs/qc_%A_%a.out
#SBATCH --error=/cluster/scratch/iglavinchesk/3_PacBio/logs/qc_%A_%a.err

# =============================================================================
# PATHS
# =============================================================================
OUT_DIR="/cluster/scratch/iglavinchesk/3_PacBio/1_assemblies"
QC_DIR="/cluster/scratch/iglavinchesk/3_PacBio/2_qc"

mkdir -p "$QC_DIR"

# =============================================================================
# LOAD MODULES
# =============================================================================
source /cluster/project/gdc/shared/stack/GDCstack.sh
module load compleasm/0.2.7
module load asstats/17.02

# =============================================================================
# BUSCO LINEAGE
# Zymoseptoria tritici is a Pezizomycotina fungus
# pezizomycotina_odb10 is the appropriate lineage
# compleasm will auto-download the database on first run to $COMPLEASM_DB
# Set the download location to scratch to avoid home quota issues
# =============================================================================
export COMPLEASM_DB="/cluster/scratch/iglavinchesk/3_PacBio/compleasm_db"
mkdir -p "$COMPLEASM_DB"
LINEAGE="pezizomycotina_odb10"

# =============================================================================
# SAMPLE LIST (must match run_assembly_array.sh exactly)
# =============================================================================
SAMPLES=(
    "3D7_dim2_18C_R1_p"
    "3D7_dim2_18C_R2_p"
    "3D7_dim2_18C_R3_p"
    "3D7_dim2_parent"
    "3D7_WT_18C_R1_p"
    "3D7_WT_18C_R2_p"
    "3D7_WT_18C_R3_p"
    "3D7_WT_parent"
    "IPO323_dim2_18C_R1_p"
    "IPO323_dim2_18C_R1_sc"
    "IPO323_dim2_18C_R2_sc"
    "IPO323_dim2_18C_R3_p"
    "IPO323_dim2_18C_R3_sc"
    "IPO323_dim2_28C_R1_p"
    "IPO323_dim2_28C_R1_sc"
    "IPO323_dim2_28C_R2_p"
    "IPO323_dim2_28C_R2_sc"
    "IPO323_dim2_28C_R3_p"
    "IPO323_dim2_28C_R3_sc"
    "IPO323_dim2_parent"
    "IPO323_WT_18C_R1_p"
    "IPO323_WT_18C_R1_sc"
    "IPO323_WT_18C_R2_p"
    "IPO323_WT_18C_R2_sc"
    "IPO323_WT_18C_R3_p"
    "IPO323_WT_18C_R3_sc"
    "IPO323_WT_28C_R1_sc"
    "IPO323_WT_28C_R2_p"
    "IPO323_WT_28C_R2_sc"
    "IPO323_WT_28C_R3_p"
    "IPO323_WT_28C_R3_sc"
    "IPO323_WT_parent"
    "IR0126B_dim2_18C_R1_p"
    "IR0126B_dim2_18C_R1_sc"
    "IR0126B_dim2_18C_R2_p"
    "IR0126B_dim2_18C_R2_sc"
    "IR0126B_dim2_18C_R3_p"
    "IR0126B_dim2_18C_R3_sc"
    "IR0126B_dim2_28C_R1_p"
    "IR0126B_dim2_28C_R1_sc"
    "IR0126B_dim2_28C_R2_p"
    "IR0126B_dim2_28C_R2_sc"
    "IR0126B_dim2_28C_R3_sc"
    "IR0126B_dim2_parent"
    "IR0126B_WT_18C_R1_p"
    "IR0126B_WT_18C_R1_sc"
    "IR0126B_WT_18C_R2_p"
    "IR0126B_WT_18C_R2_sc"
    "IR0126B_WT_18C_R3_p"
    "IR0126B_WT_18C_R3_sc"
    "IR0126B_WT_28C_R1_p"
    "IR0126B_WT_28C_R1_sc-1"
    "IR0126B_WT_28C_R1_sc-2"
    "IR0126B_WT_28C_R2_p"
    "IR0126B_WT_28C_R2_sc"
    "IR0126B_WT_parent"
    "IR0148B_dim2_18C_R1_p"
    "IR0148B_dim2_18C_R2_p"
    "IR0148B_dim2_parent"
    "IR0148B_WT_18C_R1_p"
    "IR0148B_WT_18C_R3_p"
    "IR0148B_WT_parent"
    "ISY92_+dim2_18C_R1_p"
    "ISY92_+dim2_18C_R2_p"
    "ISY92_-dim2_18C_R1_p"
    "ISY92_-dim2_18C_R3_p"
    "ISY92_+dim2_parent"
    "ISY92_-dim2_parent"
    "ISY92_WT_18C_R1_p"
    "ISY92_WT_18C_R2_p"
    "ISY92_WT_18C_R3_p"
    "ISY92_WT_parent"
)

# =============================================================================
# GET THIS JOB'S SAMPLE
# =============================================================================
SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"
ASSEMBLY="${OUT_DIR}/${SAMPLE}/ragtag/ragtag.scaffold.fasta"
SAMPLE_QC_DIR="${QC_DIR}/${SAMPLE}"

echo "======================================================"
echo "Sample   : $SAMPLE"
echo "Assembly : $ASSEMBLY"
echo "Start    : $(date)"
echo "======================================================"

if [[ ! -f "$ASSEMBLY" ]]; then
    echo "ERROR: Assembly not found: $ASSEMBLY"
    echo "Has run_assembly_array.sh completed for this sample?"
    exit 1
fi

mkdir -p "$SAMPLE_QC_DIR"

# =============================================================================
# STEP 1: assembly-stats (fast N50/contig summary)
# =============================================================================
echo "--- Running assembly-stats ---"
assembly-stats "$ASSEMBLY" > "${SAMPLE_QC_DIR}/assembly_stats.txt"
echo "assembly-stats done"

# =============================================================================
# STEP 2: compleasm (BUSCO via lineage database)
# =============================================================================
if [[ -d "${SAMPLE_QC_DIR}/compleasm" ]]; then
    echo "compleasm output exists, skipping."
else
    echo "--- Running compleasm ---"
    compleasm.py run \
        -a "$ASSEMBLY" \
        -o "${SAMPLE_QC_DIR}/compleasm" \
        -l "$LINEAGE" \
        -L "$COMPLEASM_DB" \
        -t "$SLURM_CPUS_PER_TASK"
    echo "compleasm done: $(date)"
fi

echo "======================================================"
echo "QC complete: $SAMPLE"
echo "Results in : $SAMPLE_QC_DIR"
echo "End time   : $(date)"
echo "======================================================"