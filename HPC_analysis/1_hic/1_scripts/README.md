You need a samples.tsv like:

sample	strain	genotype	assembly	hic_r1	hic_r2	enzymes

then run submit_hic.sh which will trim, map, build the matrix, sum the bins to specified bin sizes and plot the merged matrices (for hicexplorer).

and run run_hicberg.sh for hicberg multi mapping read re-allocation.

