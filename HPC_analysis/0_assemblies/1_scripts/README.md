Assembly pipeline is *NOT* fully automated. Can run steps 1-7 in one go, but requires manual curation of files at step 7,8,9. It can probably be automated but for the number of assemblies here it does not make sense and here it's more important to have *high confidence* in our assemblies and SVs rather than high throughput. 

Current pipeline is:
1. Copy reads files from project directory (where raw files live), unpack the HiFi .tars and merge HiFi reads from multiple files.
- At some point had issues with incomplete file merging, so added check to count the number of reads in each individual HiFi file and compare to the final read file to make sure everything is where it should be.
  
2. INPUT: raw HiFi reads; OUTPUT: hifiasm contigs

3. INPUT: hifiasm contigs, Hi-C reads; OUTPUT: yahs scaffolds

4. INPUT: yahs scaffolds (+references), HiFi reads; OUTPUT: bedgraph of binned mapping depth, number of spanning reads per bin, and mean/median genome depth coverage.
- Here is the first time to use the genome references. For IPO323 I use the full assembly (+chr 18, +mt) and for IR0126B I use the IR0126B reference (chr22 as assembled in previous paper (hifiasm), +mt from IPO323 assembly). 

5. INPUT: bedgraphs from 4. OUTPUT: bedgraphs with bin labels for:
- DEPTH_NO_SPAN (regular coverage depth, but no spanning read over bin) > indicates split/rearrangement of the scaffold/chrom
- DUP (>1.75 read depth) > indicates collapsed duplication
- NO_READS > indicates either misassembly/deletion OR extended duplication resulting in MAPQ=0 and no unique mapping reads. ----> to validate rerun 04-05 with MAPQ>=0; check map2REF (if extended duplication map2REF is going to have DUP at the same region (=collapsed dup; needs step 06 pafs to check exact locations)); or excise duplicated region and align it to itself with minimap2 or smth.

6. INPUT: output from 05, references, yahs scaffolds. OUTPUT: reference <> yahs scaffold .paf alignment (used to find homologous regions between assemblies (AND to name scaffolds into reference chromosomes lol); svim-asm SV .vcf calls (yahs scaffolds vs. ref)
   
7. INPUT: output from 04+05. OUTPUT: 
