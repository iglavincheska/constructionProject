#!/bin/bash
# =============================================================================
# 03 - competitive-mapping decontamination on FASTQ (samples with decontam=yes;
#      currently IR0126B_dim2_parent, contaminant = IPO323 reads).
# Every read is aligned (minimap2 -ax map-hifi) to its own strain reference (target)
# and to the IPO323 reference (contaminant); penalty = NM + clipped bases of the
# primary alignment. A read is KEPT only if target MAPQ >= $DECONTAM_MIN_MAPQ and the
# IPO323 penalty is >= $DECONTAM_MARGIN higher (or it has no IPO323 alignment).
# Contaminant, ambiguous, low-MAPQ and target-unaligned reads are removed. The FASTQ
# is then subset by read name with seqkit grep.
# Output: $READS_DIR/<s>.decontam.fastq.gz (hifiasm input), <s>.decontam.tsv,
#         <s>.decontam_hist.tsv, <s>.decontam_reads.tsv.gz
# =============================================================================
#SBATCH --job-name=03_decontam
#SBATCH --array=4                   # overridden by run_all.sh (decontam_indices)
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=3G
#SBATCH --time=06:00:00
#SBATCH --output=/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/2_results/logs/03_decontam_%A_%a.log
set -euo pipefail
source /cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts/00_config.sh

i=$SLURM_ARRAY_TASK_ID
S=$(sample_field "$i" 1); ST=$(sample_field "$i" 2); DC=$(sample_field "$i" 5)
[[ "$DC" == yes ]] || { echo "ERROR: $S has decontam='$DC' in samples.tsv"; exit 1; }
[[ "$ST" != "$DECONTAM_CONTAM" ]] || { echo "ERROR: $S is itself $DECONTAM_CONTAM"; exit 1; }
IN="$READS_DIR/$S.ccs.merged.fastq.gz"; OUT="$READS_DIR/$S.decontam.fastq.gz"
[[ -s "$IN" ]] || { echo "ERROR: input missing: $IN"; exit 1; }

gdc_modules minimap2 samtools seqkit
minimap2 --version; samtools --version | head -1; seqkit version

X="$READS_DIR/decontam_$S"; rm -rf "$X"; mkdir -p "$X"; export TMPDIR="$X"
for r in target contam; do
    if [[ $r == target ]]; then REF=$(ref_of "$ST"); else REF=$(ref_of "$DECONTAM_CONTAM"); fi
    [[ -s "$REF" ]] || { echo "ERROR: reference missing: $REF"; exit 1; }
    echo "[$(date)] $r: $REF"
    # primary alignments only (-F 2308 = unmapped|secondary|supplementary); drop SEQ/QUAL
    minimap2 -ax map-hifi --secondary=no -t "$SLURM_CPUS_PER_TASK" "$REF" "$IN" 2> "$X/$r.minimap2.log" \
      | samtools view -F 2308 - | cut -f1-6,12- > "$X/$r.sam.txt"
    echo "  primary alignments: $(wc -l < "$X/$r.sam.txt")"
done

python3 "$P/decontam_assign.py" "$X/target.sam.txt" "$X/contam.sam.txt" "$X/keep.txt" \
    "$READS_DIR/$S.decontam_reads.tsv.gz" "$READS_DIR/$S.decontam.tsv" "$S" \
    --min-mapq "$DECONTAM_MIN_MAPQ" --margin "$DECONTAM_MARGIN" --hist "$READS_DIR/$S.decontam_hist.tsv"

rm -f "$OUT"
# seqkit grep matches the read ID (first word of the header), same as the SAM QNAME
seqkit grep -j "$SLURM_CPUS_PER_TASK" -f "$X/keep.txt" "$IN" -o "$OUT.tmp.fastq.gz"
n_keep=$(wc -l < "$X/keep.txt")
n_out=$(seqkit stats -T "$OUT.tmp.fastq.gz" | awk 'NR==2{print $4}')
n_in=$(seqkit stats -T "$IN" | awk 'NR==2{print $4}')
[[ $n_keep -eq $n_out ]] || { echo "ERROR: keep list $n_keep != reads written $n_out"; exit 1; }
mv "$OUT.tmp.fastq.gz" "$OUT"
rm -rf "$X"
echo "$S: $n_out of $n_in reads kept -> $OUT"
