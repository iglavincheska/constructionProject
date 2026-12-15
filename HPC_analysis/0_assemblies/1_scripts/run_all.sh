#!/bin/bash
# Submit the whole pipeline with afterok dependencies:
#   01 merge -> 02 validate -> 03 decontam (decontam=yes rows) -> 04 hifiasm -> 05 YaHS (rows with Hi-C)
# Edit samples.tsv first. Usage:
#   bash /cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts/run_all.sh
set -euo pipefail
P=/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts
source "$P/00_config.sh"

keep() { [[ -z "${ONLY:-}" ]] && echo "$1" || comm -12 <(tr , '\n' <<<"$1" | sort) <(tr , '\n' <<<"$ONLY" | sort) | paste -sd, ; }
ALL=${ONLY:-$(all_indices)}; DC=$(keep "$(decontam_indices)"); HIC=$(keep "$(hic_indices)")

echo "samples: $ALL | decontam: ${DC:-none} | Hi-C: ${HIC:-none}"
sample_rows | awk -F'\t' '{printf "  %2d %-26s decontam=%-3s hic=%s\n", NR, $1, $5, ($6=="-"?"no":"yes")}'

j1=$(sbatch --parsable --array="$ALL%10" "$P/01_merge_reads.slurm.sh")
j2=$(sbatch --parsable --array="$ALL%10" --dependency=afterok:$j1 "$P/02_validate_reads.slurm.sh")
prev=$j2; j3=none
if [[ -n "$DC" ]]; then
    j3=$(sbatch --parsable --array="$DC" --dependency=afterok:$j2 "$P/03_decontam.slurm.sh")
    prev=$j3
fi
j4=$(sbatch --parsable --array="$ALL%10" --dependency=afterok:$prev "$P/04_hifiasm.slurm.sh")
j5=none
if [[ -n "$HIC" ]]; then
    j5=$(sbatch --parsable --array="$HIC%5" --dependency=afterok:$j4 "$P/05_yahs.slurm.sh")
fi
echo "submitted: merge $j1 -> validate $j2 -> decontam $j3 -> hifiasm $j4 -> yahs $j5"
echo "logs: $LOGS"
