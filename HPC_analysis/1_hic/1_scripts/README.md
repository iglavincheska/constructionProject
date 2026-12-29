You need a samples.tsv like:

# sample	strain	genotype	assembly	hic_r1	hic_r2	enzymes
IPO323_WT_18C_R3_SC2	IPO323	WT	IPO323_WT_18C_R3_SC2.final.fa	1-1-05112026_ipo323_r3_sc2/results/ipo323-wt18r3sc_a94c9571-4380-4cf3-9513-762fe0e672ff/customer_delivery_dir/ESM004361_hic_r1.fastq.gz	1-1-05112026_ipo323_r3_sc2/results/ipo323-wt18r3sc_a94c9571-4380-4cf3-9513-762fe0e672ff/customer_delivery_dir/ESM004361_hic_r2.fastq.gz	GATC,CTNAG,GANTC,TTAA

then run submit_hic.sh which will trim, map, build the matrix, sum the bins to specified bin sizes and plot the merged matrices.
