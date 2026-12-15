#!/bin/bash
# =============================================================================
# SLURM array job: hifiasm de novo assembly + RagTag scaffolding
# One job per sample (72 total)
# Submit with: sbatch run_assembly_array.sh
# =============================================================================

#SBATCH --job-name=hifiasm_array
#SBATCH --array=0-1%10          # 72 samples, max 10 running simultaneously
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=12G
#SBATCH --time=02:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/3_PacBio/logs/assembly_%A_%a.out
#SBATCH --error=/cluster/scratch/iglavinchesk/3_PacBio/logs/assembly_%A_%a.err

# =============================================================================
# PATHS
# =============================================================================
READS_DIR="/cluster/scratch/iglavinchesk/3_PacBio/0_data/postevol_Pacbio/merged_fastq"
REF_DIR="/cluster/work/gdc/shared/p958/0_raw_data/2_RNAseq/2_reference_genomes/assemblies"
OUT_DIR="/cluster/scratch/iglavinchesk/3_PacBio/1_assemblies_test"
LOG_DIR="/cluster/scratch/iglavinchesk/3_PacBio/logs"

mkdir -p "$OUT_DIR" "$LOG_DIR"

# =============================================================================
# LOAD MODULES (GDC stack)
# =============================================================================
source /cluster/project/gdc/shared/stack/GDCstack.sh
module load hifiasm/0.25.0

# =============================================================================
# SAMPLE LIST
# All 72 .fastq.gz files (excluding validation/report files)
# NOTE: ISY92 +/- dim2 samples contain special characters — handled via array
# =============================================================================
SAMPLES=(
    "IPO323_dim2_18C_R2_sc"
    "IPO323_dim2_parent"
    "IPO323_WT_18C_R3_sc"
    "IPO323_WT_28C_R3_sc"
    "IPO323_WT_parent"
    "IR0126B_dim2_18C_R2_sc"
    "IR0126B_dim2_parent"
    "IR0126B_WT_18C_R2_sc"
    "IR0126B_WT_parent"
)

# =============================================================================
# STRAIN -> REFERENCE MAPPING FUNCTION
# =============================================================================
get_reference() {
    local sample="$1"
    if [[ "$sample" == 3D7* ]]; then
        echo "${REF_DIR}/ST99CH_3D7.fa"
    elif [[ "$sample" == IPO323* ]]; then
        echo "${REF_DIR}/Zymoseptoria_tritici.MG2.dna.toplevel.mt+.fa"
    elif [[ "$sample" == IR0126B* ]]; then
        echo "${REF_DIR}/IR01_26b.fa"
    elif [[ "$sample" == IR0148B* ]]; then
        echo "${REF_DIR}/IR01_48b.fa"
    elif [[ "$sample" == ISY92* ]]; then
        echo "${REF_DIR}/ISY92.fa"
    else
        echo "UNKNOWN"
    fi
}

# =============================================================================
# GET THIS JOB'S SAMPLE
# =============================================================================
SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"
READS="${READS_DIR}/${SAMPLE}.ccs.merged.fastq.gz"
REFERENCE=$(get_reference "$SAMPLE")

echo "======================================================"
echo "SLURM array task ID : $SLURM_ARRAY_TASK_ID"
echo "Sample              : $SAMPLE"
echo "Reads               : $READS"
echo "Start time          : $(date)"
echo "======================================================"

# Sanity checks
if [[ ! -f "$READS" ]]; then
    echo "ERROR: Reads file not found: $READS"
    exit 1
fi

# =============================================================================
# STEP 1: HIFIASM DE NOVO ASSEMBLY
# =============================================================================
ASM_DIR="${OUT_DIR}/${SAMPLE}/hifiasm"
mkdir -p "$ASM_DIR"

# Skip if primary contig FASTA already exists (allows safe re-runs)
if [[ -f "${ASM_DIR}/${SAMPLE}.p_ctg.fa" ]]; then
    echo "Hifiasm output already exists, skipping assembly step."
else
    echo "--- Running hifiasm ---"
    hifiasm \
        -o "${ASM_DIR}/${SAMPLE}" \
        -t "$SLURM_CPUS_PER_TASK" \
        "$READS"

    # Convert primary contig GFA -> FASTA
    awk '/^S/{print ">"$2; print $3}' \
        "${ASM_DIR}/${SAMPLE}.bp.p_ctg.gfa" \
        > "${ASM_DIR}/${SAMPLE}.p_ctg.fa"

    echo "Hifiasm done: $(date)"
fi

# Check assembly was produced
if [[ ! -s "${ASM_DIR}/${SAMPLE}.p_ctg.fa" ]]; then
    echo "ERROR: Hifiasm produced an empty or missing primary contig FASTA."
    exit 1
fi

# =============================================================================
# DONE
# =============================================================================
echo "======================================================"
echo "Finished: $SAMPLE"
echo "Assembly : ${ASM_DIR}/${SAMPLE}.p_ctg.fa"
echo "End time : $(date)"
echo "======================================================"