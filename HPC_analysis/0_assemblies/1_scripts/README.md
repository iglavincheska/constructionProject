Assembly pipeline is *NOT* fully automated and pipeline is a bit rough. Steps 1-7 can be run in one go (run_all.sh), and that gives you the first round of assembled scaffolds from hifiasm+yahs, as well as mapping to scaffolds, mapping to reference genome and flagging any strange areas. Technically, the files generated from 04-07 should be sufficient to flag and investigate potential misassemblies at this stage. BUT, I did do A LOT of manual curation, and spot checking of spanning reads, depth coverage etc etc. I did not spend too much effort in trying to automate this as I prioritized *high confidence* in our assemblies and SVs rather than high throughput (and we only have 7 genomes soooo....). 

All paths and required modules are specified in 00_config.sh

Current pipeline is:
1. Copy reads files from project directory (where raw files live), unpack the HiFi .tars and merge HiFi reads from multiple files.
  - At some point had issues with incomplete file merging, so added check to count the number of reads in each individual HiFi file and compare to the final read file to make sure everything is where it should be.
  
2. INPUT: raw HiFi reads; OUTPUT: hifiasm contigs

3. INPUT: hifiasm contigs, Hi-C reads; OUTPUT: yahs scaffolds

4. INPUT: yahs scaffolds (+references), HiFi reads; OUTPUT: BAM files of mapped reads 2self and 2REF
  - Here is the first time to use the genome references. For IPO323 I use the full assembly (+chr 18, +mt) and for IR0126B I use the IR0126B reference (chr22 as assembled in previous paper (hifiasm), +mt from IPO323 assembly). 

5. INPUT: BAMs from 4. OUTPUT: bedgraph of binned mapping depth, number of spanning reads per bin, and mean/median genome depth coverage; at bin sizes 10bp, 1kb and 5kb (default). bedgraphs have bin labels for:
  - DEPTH_NO_SPAN (regular coverage depth, but no spanning read over bin) > indicates split/rearrangement of the scaffold/chrom
  - DUP (>1.75 read depth) > indicates collapsed duplication
  - NO_READS > indicates either misassembly/deletion OR extended duplication resulting in MAPQ=0 and no unique mapping reads. ----> to validate rerun 04-05 with MAPQ>=0; check map2REF (if extended duplication map2REF is going to have DUP at the same region (=collapsed dup; needs step 06 pafs to check exact locations)); or excise duplicated region and align it to itself with minimap2 or smth.

6. INPUT: output from 05, references, yahs scaffolds. OUTPUT: reference <> yahs scaffold .paf alignment (used to find homologous regions between assemblies (AND to name scaffolds into reference chromosomes lol); svim-asm SV .vcf calls (yahs scaffolds vs. ref)
   
7. INPUT: output from 04+05. OUTPUT: bed and tsv files of rearrangements and duplications from svim-asm .vcf and the depth coverage flagged bedgraphs. Gives notes on variation congruency (ie are the vcd and depth bedgraphs in agreement or not). Possible outcomes are:
- FROM REARRANGEMENT CHECK (.rearrangement_check.tsv; for INV/BND)
  - CONFIRMED: both .vcf and depth mapping agree on the presence of a junction (break in synteny from parent REF; can be translocation or inversion). In .vcf it's annotated as INV or BND; and in the depth mapping 2REF there is 0 spanning reads at junction point but normal depth coverage; in mapping 2self there is normal spanning/depth coverage. 
  - JOIN_NOT_SPANNED: *Missasembly candidate*; .vcf and mapping 2REF indicates the presence of INV/BND but, 2self mapping also has no spanning reads at assembled junction.
  - NO_BND: The 2self and 2REF mapping agree on the presence of a correctly assembled junction, but the rearrangement is not present in the .vcf. 
  - NO_BND_AND_BREAK: *Misassembly candidate*; Both the 2self and 2REF mapping have a drop in spanning reads at assumed junction, but no .vcf; and drop in spanning reads in 2self indicates misassembly.
  - MATCHED_OTHER_SVTYPE: *Not a rearrangement* 2self and 2REF mapping look like presence of a rearrangement junction, but .vcf identifies an indel at the same location > likely 2self/2REF is artifact of having a large indel with drop in spanning reads at border.
  - BND_NOT_SUPPORTED: .vcf indicates presence of BND/INV but not supported by 2self/2REF mapping (no drop in spanning reads in 2REF) 
  - UNEXPECTED_BREAK: *Misassembly candidate*; .vcf and 2REF look normal but 2self shows drop in spanning reads. 
- FROM DUPLICATION CHECK (.dup_classification.tsv; for DUPs)
  - For the assemblies I generally focused on DUPs larger than >20kb that would have significant effect on my downstream mapping, the rest I decided to ignore for not and leave as structural variants for the final SV calls. I also needed to generate a coverage bedgraph at this point which I can use to normalize for my RNAseq/ChIPseq/HiC signal in downstream analysis.
  - COLLAPSED_CNV: Region spanning 2x mapping depth in 2self and 2REF, meaning the duplication is collapsed.
  - COLLAPSED_SAME_CN: *Misassembly candidate*; Duplication is collapsed relative to reference genome, can potentially use reference genome as template to correctly scaffold and extend the duplication. Duplication is present in the parent and therefore is not new.
  - EXPANDED_CNV: 2REF shows 2x mapping depth, but 2self has no unique mapping reads at the same region indicating that because multi mappers map with MAPQ=0 and are filtered out of the .bams, that this duplication is extended. Needs junction spanning reads to confirm correct assembly. 
  - EXPANDED_SAME_CN: Duplication is expanded in new assembly and collapsed in REF.
  - DIVERGED_CNV: *Manual check*; 2REF shows >1.8 mapping depth, but 2self has neither DUP nor DEPTH_NO_SPAN. Could be that region has lower mappability and therefore doesn't reach the >1.8 depth cut-off for a collapsed duplication. Either way, needs to be checked to properly decide.
  - UNPROJECTED: Region with no syntenic REF counterpart from the .paf. New sequence.

Also check the unplaced scaffolds and add them to the edit according to what they represent (eg 4b, 11b for scaffolds containing unplaced alternative assembly)

AFTER STEP 07: Manual checking and curation of translocations, inversions, large duplications, misassemblies etc etc etc
To edit an assembly can create an edit file in: edits/ with the following format:
  PART    <object>  <part>  <scaffold>  <start>  <end>  <orient>
  GAP     <object>  <part>  <length>    <type>   <linkage>  <evidence>
  RENAME  <scaffold>  <new_name>  [<orient>]
  DROP    <scaffold>

When it's done, you can run orient_rename.sh and for each edit file it will make the edits and for the rest only rename and orient according to the REF genome. At this steps I am keeping all scaffolds and anything which does not map to a full chromosome and rDNA and mtDNA. 

FINALLY, run check_final.sh to redo steps 04-07 on the new assemblies and re-check manually if there's any misassemblies. After that assemblies can be used for Hi-C mapping. 

