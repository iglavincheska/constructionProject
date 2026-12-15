#!/bin/bash
#SBATCH --job-name=ccs_xref_qc_qm
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=4G
#SBATCH --time=04:00:00
#SBATCH --array=1-100
#SBATCH --output=ccs_xref_qm.%A_%a.log

set -euo pipefail

# Inputs
MANIFEST="${MANIFEST:-/cluster/scratch/iglavinchesk/3_PacBio/0_data/postevol_Pacbio/samples_B1/BMK_DATA_20251126184553_1/Data/sampleName_clientId.sanitized copy.txt}"
MERGED_DIR="${MERGED_DIR:-/cluster/scratch/iglavinchesk/3_PacBio/0_data/postevol_Pacbio/merged_fastq}"
REFLIST="${REFLIST:-/cluster/scratch/iglavinchesk/3_PacBio/1_scripts/ref5.list}"
OUTDIR="${OUTDIR:-/cluster/scratch/iglavinchesk/3_PacBio/0_data/postevol_Pacbio/contam_qc_questionmark}"
TMPBASE="${TMPBASE:-${SLURM_TMPDIR:-/tmp}/${USER}/contam_qm_${SLURM_JOB_ID:-manual}}"
IDX_DIR="${IDX_DIR:-/cluster/scratch/iglavinchesk/3_PacBio/1_scripts/pbmm2_index}"

mkdir -p "$OUTDIR" "$TMPBASE" "$IDX_DIR"

# Optional env setup
source /cluster/project/gdc/shared/stack/GDCstack.sh 2>/dev/null || true
module load pbmm2 2>/dev/null || true
module load samtools/1.22.1 2>/dev/null || module load samtools/1.16.1 2>/dev/null || true

command -v pbmm2 >/dev/null || { echo "ERROR: pbmm2 not found"; exit 1; }
command -v samtools >/dev/null || { echo "ERROR: samtools not found"; exit 1; }

[[ -s "$MANIFEST" ]] || { echo "ERROR: missing MANIFEST $MANIFEST"; exit 1; }
[[ -s "$REFLIST" ]] || { echo "ERROR: missing REFLIST $REFLIST"; exit 1; }

# Build/check indexes once for each reference (safe under array due to lock).
IDX_LOCK="$OUTDIR/.pbmm2_index.lock"
(
  flock -x 201
  while IFS= read -r REF; do
    [[ -z "$REF" ]] && continue
    [[ -s "$REF" ]] || { echo "ERROR: REF missing in REFLIST: $REF"; exit 1; }
    ref_base="$(basename "$REF")"
    MMI="${IDX_DIR}/${ref_base}.pbmm2.mmi"
    if [[ ! -s "$MMI" ]]; then
      echo "Building index: $MMI"
      pbmm2 index "$REF" "$MMI"
    fi
    [[ -s "${REF}.fai" ]] || samtools faidx "$REF"
  done < "$REFLIST"
) 201>"$IDX_LOCK"

QM_SAMPLES="$TMPBASE/qm_samples.list"
FASTQ_LIST="$TMPBASE/qm_fastq.list"

# 1) Get samples whose row has ?? path in manifest.
awk -F '\t' '$0 ~ /\?\?\// {print $1}' "$MANIFEST" | sort -u > "$QM_SAMPLES"
[[ -s "$QM_SAMPLES" ]] || { echo "ERROR: no ?? samples found in manifest"; exit 1; }

# 2) Map to merged FASTQ files.
> "$FASTQ_LIST"
while IFS= read -r s; do
  [[ -z "$s" ]] && continue
  fq="$MERGED_DIR/${s}.ccs.merged.fastq.gz"
  if [[ -s "$fq" ]]; then
    echo "$fq" >> "$FASTQ_LIST"
  else
    echo "WARN: merged FASTQ missing for sample $s ($fq)" >&2
  fi
done < "$QM_SAMPLES"

[[ -s "$FASTQ_LIST" ]] || { echo "ERROR: no merged FASTQ found for ?? samples"; exit 1; }

NFASTQ=$(wc -l < "$FASTQ_LIST")
NREF=$(wc -l < "$REFLIST")
NTOTAL=$((NFASTQ * NREF))

if (( SLURM_ARRAY_TASK_ID > NTOTAL )); then
  echo "Task ${SLURM_ARRAY_TASK_ID} > ${NTOTAL}; nothing to do."
  exit 0
fi

# Map array index -> (fastq_index, ref_index), ref varies fastest
ref_i=$(( (SLURM_ARRAY_TASK_ID - 1) % NREF + 1 ))
fq_i=$(( (SLURM_ARRAY_TASK_ID - 1) / NREF + 1 ))

FASTQ=$(sed -n "${fq_i}p" "$FASTQ_LIST")
REF=$(sed -n "${ref_i}p" "$REFLIST")

[[ -s "$FASTQ" ]] || { echo "ERROR: FASTQ missing: $FASTQ"; exit 1; }
[[ -s "$REF" ]] || { echo "ERROR: REF missing: $REF"; exit 1; }

ref_base="$(basename "$REF")"
MMI="${IDX_DIR}/${ref_base}.pbmm2.mmi"
[[ -s "$MMI" ]] || { echo "ERROR: missing index $MMI"; exit 1; }

sample="$(basename "$FASTQ" .ccs.merged.fastq.gz)"
ref_name="$(basename "$REF")"

TMPDIR="$TMPBASE/${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$TMPDIR"
export TMPDIR

BAM="$TMPDIR/${sample}__${ref_name}.bam"

echo "[$(date)] sample=$sample ref=$ref_name task=${SLURM_ARRAY_TASK_ID}/${NTOTAL}"

# Align (sorted BAM)
pbmm2 align --preset CCS -j "${SLURM_CPUS_PER_TASK}" \
  "$MMI" "$FASTQ" "$BAM" --sort

# Metrics from samtools stats
stats_txt="$TMPDIR/stats.txt"
samtools stats "$BAM" > "$stats_txt"

reads_mapped=$(awk -F '\t' '$1=="SN" && $2=="reads mapped:" {print $3}' "$stats_txt" | head -n1)
err_rate=$(awk -F '\t' '$1=="SN" && $2=="error rate:" {print $3}' "$stats_txt" | head -n1)
avg_len=$(awk -F '\t' '$1=="SN" && $2=="average length:" {print $3}' "$stats_txt" | head -n1)

# Coverage-based metrics
cov_tsv="$TMPDIR/cov.tsv"
samtools coverage "$BAM" > "$cov_tsv"

genome_cov_frac=$(awk -F '\t' '
  NR==1{next}
  {
    len = $3 - $2 + 1;
    tot_len += len;
    cov_bases += $5;
  }
  END{
    if(tot_len>0) printf("%.6f", cov_bases/tot_len); else print "NA";
  }' "$cov_tsv")

mean_mapq_wt=$(awk -F '\t' '
  NR==1{next}
  {
    cov = $5;
    tot_cov += cov;
    sum_mq += cov * $9;
  }
  END{
    if(tot_cov>0) printf("%.2f", sum_mq/tot_cov); else print "NA";
  }' "$cov_tsv")

OUTTSV="$OUTDIR/questionmark.ccs_xref_qc.tsv"
LOCK="$OUTDIR/.questionmark.ccs_xref_qc.lock"

(
  flock -x 200
  if [[ ! -s "$OUTTSV" ]]; then
    echo -e "sample\tref\treads_mapped\terror_rate\tavg_read_len\tgenome_cov_frac\tmean_mapq_weighted" > "$OUTTSV"
  fi
  echo -e "${sample}\t${ref_name}\t${reads_mapped:-NA}\t${err_rate:-NA}\t${avg_len:-NA}\t${genome_cov_frac}\t${mean_mapq_wt}" >> "$OUTTSV"
) 200>"$LOCK"

rm -f "$BAM" "$BAM.bai" "$stats_txt" "$cov_tsv" 2>/dev/null || true
