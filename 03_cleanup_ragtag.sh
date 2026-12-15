#!/bin/bash
# =============================================================================
# SLURM array job: mito removal → RagTag scaffolding → classify → report
# Starts from existing hifiasm primary contig FASTA output
#
# Prerequisites:
#   - run make_references.sh first to create combined references
#   - hifiasm assemblies must exist in ASM_BASE/<sample>/hifiasm/<sample>.p_ctg.fa
#
# Steps:
#   1. Mito contig removal
#      Map to IPO323 mito; remove contigs with >=90% length aligned,
#      >=90% identity, AND <=150kb size
#      Removed contigs saved to mt.fa
#   2. RagTag scaffolding
#      Input: nuclear contigs + mito contigs
#      Reference: strain-specific nuclear + IPO323 mito (from make_references.sh)
#      Mito contigs scaffold into mt_RagTag; unplaced mito stay as ptg*
#   3. Unplaced contig classification
#      Jellyfish k-mer uniqueness + TTAGGG density
#        uniqueness <0.3 AND density >=1.0/kb → tel_unplaced_N_RagTag
#        uniqueness <0.3 AND density < 1.0/kb → rep_unplaced_N_RagTag
#        uniqueness >=0.3 AND telo BOTH ends  → alt_chrom_N_RagTag
#        uniqueness >=0.3                     → unplaced_N_RagTag
#        matches mito_contig_names.txt        → mt_N_RagTag
#   4. Rename sequences
#   5. Strain origin check: unplaced + alt_chrom vs all strain references
#   6. Per-sample report (.txt + .tsv)
#
# Submit with: sbatch run_cleanup_scaffold_array.sh
# =============================================================================

#SBATCH --job-name=cleanup_scaffold
#SBATCH --array=0-10%11
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:30:00
#SBATCH --output=/cluster/scratch/iglavinchesk/3_PacBio/logs/cleanup_%A_%a.out
#SBATCH --error=/cluster/scratch/iglavinchesk/3_PacBio/logs/cleanup_%A_%a.err

# =============================================================================

set -eo pipefail

# =============================================================================
# PATHS
# =============================================================================
REF_DIR="/cluster/scratch/iglavinchesk/2_RNAseq/2_reference_genomes/assemblies"
REF_WITH_MITO_DIR="/cluster/scratch/iglavinchesk/2_RNAseq/2_reference_genomes/assemblies_with_mito"
MITO_DIR="/cluster/scratch/iglavinchesk/2_RNAseq/2_reference_genomes/mito"
ASM_BASE="/cluster/scratch/iglavinchesk/3_PacBio/1_assemblies"
OUT_DIR="/cluster/scratch/iglavinchesk/3_PacBio/2_scaffolded2parent"
LOG_DIR="/cluster/scratch/iglavinchesk/3_PacBio/logs"

# Classification thresholds
KMER_SIZE=21
UNIQUENESS_THRESHOLD=0.3    # below = repeat-rich
TELO_DENSITY_THRESHOLD=1.0  # TTAGGG hits/kb — above = telomeric
TELO_WINDOW=5000            # bp to scan at each contig end for alt_chrom detection
IDENTITY_THRESHOLD=70.0     # minimum % identity for strain origin check
MITO_MAX_SIZE=150000        # max contig size to consider as mito (~43kb expected)

mkdir -p "$OUT_DIR" "$LOG_DIR"

# =============================================================================
# LOAD MODULES
# =============================================================================
source /cluster/project/gdc/shared/stack/GDCstack.sh
module load ragtag/2.1.0
module load samtools
module load seqkit
module load jellyfish/2.2.7

# =============================================================================
# SAMPLE LIST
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
    "IR0126B_dim2_parent.clean"
    "IR0126B_WT_18C_R1_p"
    "IR0126B_WT_18C_R1_sc"
    "IR0126B_WT_18C_R2_p"
    "IR0126B_WT_18C_R2_sc"
    "IR0126B_WT_18C_R3_p"
    "IR0126B_WT_18C_R3_sc"
    "IR0126B_WT_28C_R1_p"
    "IR0126B_WT_28C_R1_sc-1"
    "IR0126B_WT_28C_R2_p"
    "IR0126B_WT_28C_R2_sc"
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

SAMPLES=(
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
)

# =============================================================================
# REFERENCE FUNCTIONS
# Strain-specific nuclear reference (for missing chrom check + strain origin)
# Combined reference (nuclear + mito, created by make_references.sh) for RagTag
# =============================================================================
get_reference() {
    local sample="$1"
    if [[ "$sample" == 3D7* ]];      then echo "${REF_DIR}/ST99CH_3D7.fa"
    elif [[ "$sample" == IPO323* ]];  then echo "/cluster/scratch/iglavinchesk/3_PacBio/2_scaffolded_clean_tests/IPO323_WT_parent/2_ragtag/IPO323_WT_parent.clean.fasta"
    elif [[ "$sample" == IR0126B* ]]; then echo "${REF_DIR}/IR01_26b.fa"
    elif [[ "$sample" == IR0148B* ]]; then echo "${REF_DIR}/IR01_48b.fa"
    elif [[ "$sample" == ISY92* ]];   then echo "${REF_DIR}/ISY92.fa"
    else echo "UNKNOWN"
    fi
}

get_combined_reference() {
    local sample="$1"
    if [[ "$sample" == 3D7* ]];      then echo "${REF_WITH_MITO_DIR}/ST99CH_3D7.fa"
    elif [[ "$sample" == IPO323* ]];  then echo "/cluster/scratch/iglavinchesk/3_PacBio/2_scaffolded_clean_tests/IPO323_WT_parent/2_ragtag/IPO323_WT_parent.clean.fasta"
    elif [[ "$sample" == IR0126B* ]]; then echo "${REF_WITH_MITO_DIR}/IR01_26b.fa"
    elif [[ "$sample" == IR0148B* ]]; then echo "${REF_WITH_MITO_DIR}/IR01_48b.fa"
    elif [[ "$sample" == ISY92* ]];   then echo "${REF_WITH_MITO_DIR}/ISY92.fa"
    else echo "UNKNOWN"
    fi
}

get_expected_ref_basename() {
    local sample="$1"
    if [[ "$sample" == 3D7* ]];      then echo "ST99CH_3D7.fa"
    elif [[ "$sample" == IPO323* ]];  then echo "/cluster/scratch/iglavinchesk/3_PacBio/2_scaffolded_clean_tests/IPO323_WT_parent/2_ragtag/IPO323_WT_parent.clean.fasta"
    elif [[ "$sample" == IR0126B* ]]; then echo "IR01_26b.fa"
    elif [[ "$sample" == IR0148B* ]]; then echo "IR01_48b.fa"
    elif [[ "$sample" == ISY92* ]];   then echo "ISY92.fa"
    else echo "UNKNOWN"
    fi
}

# =============================================================================
# GET THIS JOB'S SAMPLE
# =============================================================================
SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"
REFERENCE=$(get_reference "$SAMPLE")
COMBINED_REF=$(get_combined_reference "$SAMPLE")
EXPECTED_REF=$(get_expected_ref_basename "$SAMPLE")
MITO_REF="${MITO_DIR}/IPO323_mito.fa"
P_CTG="${ASM_BASE}/${SAMPLE}/hifiasm/${SAMPLE}.p_ctg.fa"
SAMPLEDIR="${OUT_DIR}/${SAMPLE}"
mkdir -p "$SAMPLEDIR"

echo "======================================================"
echo "SLURM array task ID : $SLURM_ARRAY_TASK_ID"
echo "Sample              : $SAMPLE"
echo "Primary contigs     : $P_CTG"
echo "Reference           : $REFERENCE"
echo "Combined reference  : $COMBINED_REF"
echo "Expected ref        : $EXPECTED_REF"
echo "Start time          : $(date)"
echo "======================================================"

# Sanity checks
if [[ ! -f "$P_CTG" || ! -s "$P_CTG" ]]; then
    echo "ERROR: Primary contig FASTA not found: $P_CTG"; exit 1
fi
if [[ "$REFERENCE" == "UNKNOWN" || ! -f "$REFERENCE" ]]; then
    echo "ERROR: Reference not found: $REFERENCE"; exit 1
fi
if [[ "$COMBINED_REF" == "UNKNOWN" || ! -f "$COMBINED_REF" ]]; then
    echo "ERROR: Combined reference not found: $COMBINED_REF"
    echo "Run make_references.sh first"; exit 1
fi
if [[ ! -f "$MITO_REF" ]]; then
    echo "ERROR: Mito reference not found: $MITO_REF"; exit 1
fi

# =============================================================================
# STEP 1: MITO CONTIG REMOVAL
# Map all primary contigs to IPO323 mito reference
# Remove contigs satisfying ALL THREE criteria:
#   >= 90% of contig length aligns (CIGAR-based)
#   >= 90% sequence identity (NM tag)
#   <= 150kb contig size (genuine mito fragments; larger = likely nuclear NUMT)
# Removed mito contigs saved to mt.fa
# Nuclear contigs passed to RagTag (along with mito for scaffolding)
# =============================================================================
MITO_OUTDIR="${SAMPLEDIR}/1_mito"
mkdir -p "$MITO_OUTDIR"

NUCLEAR_FA="${MITO_OUTDIR}/${SAMPLE}.nuclear.fa"
MITO_FA="${MITO_OUTDIR}/${SAMPLE}.mt.fa"
MITO_NAMES="${MITO_OUTDIR}/mito_contig_names.txt"

if [[ -f "$NUCLEAR_FA" && -s "$NUCLEAR_FA" ]]; then
    echo "Step 1 already done, skipping."
else
    echo "--- Step 1: Mito contig removal ---"

    minimap2 -ax asm5 -t "$SLURM_CPUS_PER_TASK" \
        "$MITO_REF" "$P_CTG" \
        | samtools view -F 4 -q 30 -b \
        | samtools sort -o "${MITO_OUTDIR}/mito_hits.bam"

    samtools index "${MITO_OUTDIR}/mito_hits.bam"

    samtools view "${MITO_OUTDIR}/mito_hits.bam" \
        | awk -v maxsize="$MITO_MAX_SIZE" '{
            cmd=$6; aln=0
            while (match(cmd, /([0-9]+)([MID=X])/, arr)) {
                aln += arr[1]
                cmd  = substr(cmd, RSTART+RLENGTH)
            }
            nm = 0
            for (i=12; i<=NF; i++) {
                if ($i ~ /^NM:i:/) nm = substr($i, 6) + 0
            }
            seqlen   = length($10)
            identity = (aln > 0)    ? (1 - nm/aln)  * 100 : 0
            cov      = (seqlen > 0) ? aln / seqlen        : 0
            if (cov >= 0.90 && identity >= 90 && seqlen <= maxsize)
                print $1
          }' \
        | sort -u > "$MITO_NAMES"

    NMITO=$(wc -l < "$MITO_NAMES")
    echo "  Mito contigs removed: $NMITO"

    if [[ "$NMITO" -gt 0 ]]; then
        awk '{print "    "$1}' "$MITO_NAMES"
        seqkit grep    -f "$MITO_NAMES" "$P_CTG" > "$MITO_FA"
        seqkit grep -v -f "$MITO_NAMES" "$P_CTG" > "$NUCLEAR_FA"
    else
        echo "  No mito contigs found."
        cp "$P_CTG" "$NUCLEAR_FA"
        touch "$MITO_FA"
    fi

    echo "Step 1 done: $(date)"
fi

N_HIFIASM=$(grep -c '^>' "$P_CTG")
N_MITO=$(grep -c '^>' "$MITO_FA" 2>/dev/null || echo 0)
N_NUCLEAR=$(grep -c '^>' "$NUCLEAR_FA")
BP_HIFIASM=$(seqkit stats -T "$P_CTG"     | awk 'NR==2{print $5}')
BP_NUCLEAR=$(seqkit stats -T "$NUCLEAR_FA" | awk 'NR==2{print $5}')
BP_MITO=$(seqkit stats -T "$MITO_FA" 2>/dev/null | awk 'NR==2{print $5}' || echo 0)

echo "--- Counts after step 1 ---"
echo "  Hifiasm  : $N_HIFIASM contigs ($BP_HIFIASM bp)"
echo "  Nuclear  : $N_NUCLEAR contigs ($BP_NUCLEAR bp)"
echo "  Mito     : $N_MITO contigs ($BP_MITO bp)"

# =============================================================================
# STEP 2: RAGTAG SCAFFOLDING
# Input: nuclear contigs + mito contigs concatenated
#   - Nuclear contigs scaffold against strain-specific chromosomes
#   - Mito contigs scaffold against IPO323 mt chromosome
#     → collapses overlapping mito assembly fragments into single mt_RagTag
#     → any mito contigs that can't be placed stay as unplaced ptg*
# Reference: combined strain nuclear + IPO323 mito (from make_references.sh)
# -u retains unplaced contigs
# =============================================================================
RAGTAG_DIR="${SAMPLEDIR}/2_ragtag"
mkdir -p "$RAGTAG_DIR"

SCAFFOLDS="${RAGTAG_DIR}/ragtag.scaffold.fasta"
REF_CHROM_LIST="${RAGTAG_DIR}/ref_chrom_ragtag_names.txt"

# Combine nuclear + mito contigs for RagTag input
ALL_FOR_RAGTAG="${RAGTAG_DIR}/${SAMPLE}.all_contigs.fa"
if [[ ! -f "$ALL_FOR_RAGTAG" || ! -s "$ALL_FOR_RAGTAG" ]]; then
    if [[ -s "$MITO_FA" ]]; then
        cat "$NUCLEAR_FA" "$MITO_FA" > "$ALL_FOR_RAGTAG"
    else
        cp "$NUCLEAR_FA" "$ALL_FOR_RAGTAG"
    fi
    echo "  Input to RagTag: $(grep -c '^>' "$ALL_FOR_RAGTAG") contigs"
fi

if [[ -f "$SCAFFOLDS" && -s "$SCAFFOLDS" ]]; then
    echo "Step 2 already done, skipping."
else
    echo "--- Step 2: RagTag scaffolding ---"

    ragtag.py scaffold \
        "$COMBINED_REF" \
        "$ALL_FOR_RAGTAG" \
        -o "$RAGTAG_DIR" \
        -t "$SLURM_CPUS_PER_TASK" \
        -u \
        2>> "${LOG_DIR}/ragtag_${SAMPLE}.log"

    echo "Step 2 done: $(date)"
fi

if [[ ! -s "$SCAFFOLDS" ]]; then
    echo "ERROR: RagTag produced empty output for $SAMPLE"; exit 1
fi

# Chromosome name list from combined reference
# Includes both nuclear chromosomes and mt
grep '^>' "$COMBINED_REF" \
    | sed 's/>//; s/ .*//' \
    | sed 's/$/_RagTag/' \
    > "$REF_CHROM_LIST"

N_PLACED=$(wc -l < "$REF_CHROM_LIST")
N_TOTAL_SCAFF=$(grep -c '^>' "$SCAFFOLDS")
N_UNPLACED=$(( N_TOTAL_SCAFF - N_PLACED ))
BP_SCAFFOLDS=$(seqkit stats -T "$SCAFFOLDS" | awk 'NR==2{print $5}')

echo "--- Counts after step 2 ---"
echo "  Placed (nuclear+mt) : $N_PLACED"
echo "  Unplaced contigs    : $N_UNPLACED"
echo "  Total bp            : $BP_SCAFFOLDS"

# Extract unplaced contigs for classification
CLASS_DIR="${SAMPLEDIR}/3_classified"
mkdir -p "$CLASS_DIR"

UNPLACED_RAW="${CLASS_DIR}/unplaced_raw.fa"
grep '^>' "$SCAFFOLDS" \
    | sed 's/>//' \
    | grep -v -Ff "$REF_CHROM_LIST" \
    > "${CLASS_DIR}/unplaced_names.txt"

seqkit grep -f "${CLASS_DIR}/unplaced_names.txt" "$SCAFFOLDS" \
    > "$UNPLACED_RAW"

# =============================================================================
# STEP 3: UNPLACED CONTIG CLASSIFICATION
#
# Signal A — K-mer uniqueness (jellyfish k=21, vs full scaffold assembly)
#   Fraction of k-mers in contig that appear exactly once in the assembly
#   < 0.3  → repeat-rich (likely telomeric/subtelomeric/TE-rich)
#   >= 0.3 → unique sequence
#
# Signal B — TTAGGG / CCCTAA density (hits per kb)
#   Counted across full contig and separately in 5kb windows at each end
#   Full density >= 1.0/kb → telomeric signal present
#   Both ends >= 1.0/kb → chromosome-scale contig with telomeres on both ends
#
# Classification:
#   uniqueness <  0.3 AND full_density >= 1.0/kb → TELOMERIC
#   uniqueness <  0.3 AND full_density <  1.0/kb → REPETITIVE
#   uniqueness >= 0.3 AND left >= 1.0 AND right >= 1.0/kb → ALT_CHROM
#   uniqueness >= 0.3 otherwise → UNIQUE
#   matches mito_contig_names.txt → treated as mito in step 4
#
# Output: classification.tsv
#   contig | length | uniqueness | ttaggg_per_kb | left_telo | right_telo | class
# =============================================================================
CLASS_TSV="${CLASS_DIR}/classification.tsv"

if [[ -f "$CLASS_TSV" ]]; then
    echo "Step 3 already done, skipping."
else
    echo "--- Step 3: Unplaced contig classification ---"

    if [[ "$N_UNPLACED" -eq 0 ]]; then
        echo "  No unplaced contigs to classify."
        echo -e "contig\tlength\tuniqueness\tttaggg_per_kb\tleft_telo_density\tright_telo_density\tclass" \
            > "$CLASS_TSV"
    else
        # Build jellyfish database from full scaffold assembly
        JF_DB="${CLASS_DIR}/assembly_kmers.jf"
        if [[ ! -f "$JF_DB" ]]; then
            echo "  Building jellyfish k-mer database (k=${KMER_SIZE})..."
            SCAFFOLDS_UC="${CLASS_DIR}/scaffolds_uppercase.fa"
            seqkit seq -u "$SCAFFOLDS" > "$SCAFFOLDS_UC"
            jellyfish count \
                -m "$KMER_SIZE" \
                -s 1G \
                -t "$SLURM_CPUS_PER_TASK" \
                -C \
                -o "$JF_DB" \
                "$SCAFFOLDS_UC"
            rm -f "$SCAFFOLDS_UC"
            echo "  Jellyfish database built."
        fi

        echo -e "contig\tlength\tuniqueness\tttaggg_per_kb\tleft_telo_density\tright_telo_density\tclass" \
            > "$CLASS_TSV"

        KMER_TMP="${CLASS_DIR}/tmp_kmers.txt"
        SEQ_TMP="${CLASS_DIR}/tmp_seq.txt"
        LEFT_TMP="${CLASS_DIR}/tmp_left.txt"
        RIGHT_TMP="${CLASS_DIR}/tmp_right.txt"

        awk '/^>/{if(name) print name"\t"seq
                  name=substr($0,2); seq=""; next}
             {seq=seq toupper($0)}
             END{if(name) print name"\t"seq}' "$UNPLACED_RAW" \
            | while IFS=$'\t' read -r ctg_name seq; do

            len=${#seq}

            if [[ "$len" -lt "$KMER_SIZE" ]]; then
                printf "%s\t%d\t.\t.\t.\t.\tUNIQUE\n" \
                    "$ctg_name" "$len" >> "$CLASS_TSV"
                continue
            fi

            # Write sequence to file — avoids "Argument list too long"
            echo "$seq" > "$SEQ_TMP"

            # K-mer uniqueness
            awk -v k="$KMER_SIZE" '
            {
                seq = $0; n = length(seq) - k + 1
                for (i = 1; i <= n; i++) {
                    kmer = substr(seq, i, k)
                    if (kmer !~ /N/) print kmer
                }
            }' "$SEQ_TMP" > "$KMER_TMP"

            UNIQUENESS=$(jellyfish query "$JF_DB" < "$KMER_TMP" 2>/dev/null \
                | awk '{t++; if($2==1) u++}
                       END{print (t>0) ? u/t : 1.0}')

            # Full-contig telomere density
            DENSITY=$(awk -v len="$len" '
            {
                s=$0; fwd=0; rev=0
                while ((p=index(s,"TTAGGG"))>0) { fwd++; s=substr(s,p+1) }
                s=$0
                while ((p=index(s,"CCCTAA"))>0) { rev++; s=substr(s,p+1) }
                printf "%.3f", (fwd+rev)/(len/1000.0)
            }' "$SEQ_TMP")

            # Left end telomere density (first TELO_WINDOW bp)
            echo "${seq:0:$TELO_WINDOW}" > "$LEFT_TMP"
            LEFT_LEN=$(wc -c < "$LEFT_TMP" | awk '{print $1+0}')
            LEFT_DENSITY=$(awk -v len="$LEFT_LEN" '
            len==0 { print 0; exit }
            {
                s=toupper($0); fwd=0; rev=0
                while ((p=index(s,"TTAGGG"))>0) { fwd++; s=substr(s,p+1) }
                s=toupper($0)
                while ((p=index(s,"CCCTAA"))>0) { rev++; s=substr(s,p+1) }
                printf "%.3f", (fwd+rev)/(len/1000.0)
            }' "$LEFT_TMP")

            # Right end telomere density (last TELO_WINDOW bp)
            RIGHT_START=$(( len - TELO_WINDOW ))
            [[ "$RIGHT_START" -lt 0 ]] && RIGHT_START=0
            echo "${seq:$RIGHT_START}" > "$RIGHT_TMP"
            RIGHT_LEN=$(wc -c < "$RIGHT_TMP" | awk '{print $1+0}')
            RIGHT_DENSITY=$(awk -v len="$RIGHT_LEN" '
            len==0 { print 0; exit }
            {
                s=toupper($0); fwd=0; rev=0
                while ((p=index(s,"TTAGGG"))>0) { fwd++; s=substr(s,p+1) }
                s=toupper($0)
                while ((p=index(s,"CCCTAA"))>0) { rev++; s=substr(s,p+1) }
                printf "%.3f", (fwd+rev)/(len/1000.0)
            }' "$RIGHT_TMP")

            # Classify
            CLASS=$(awk \
                -v u="$UNIQUENESS" -v d="$DENSITY" \
                -v ld="$LEFT_DENSITY" -v rd="$RIGHT_DENSITY" \
                -v ut="$UNIQUENESS_THRESHOLD" -v tt="$TELO_DENSITY_THRESHOLD" \
                'BEGIN {
                    if (u+0 < ut+0) {
                        if (d+0 >= tt+0) print "TELOMERIC"
                        else             print "REPETITIVE"
                    } else {
                        if (ld+0 >= tt+0 && rd+0 >= tt+0) print "ALT_CHROM"
                        else                               print "UNIQUE"
                    }
                }')

            printf "%s\t%d\t%.4f\t%s\t%s\t%s\t%s\n" \
                "$ctg_name" "$len" "$UNIQUENESS" \
                "$DENSITY" "$LEFT_DENSITY" "$RIGHT_DENSITY" "$CLASS" \
                >> "$CLASS_TSV"

        done

        rm -f "$KMER_TMP" "$SEQ_TMP" "$LEFT_TMP" "$RIGHT_TMP"

        echo "  Classification summary:"
        awk 'NR>1 {counts[$7]++}
             END{for(c in counts) printf "    %-15s: %d\n", c, counts[c]}' \
            "$CLASS_TSV"
    fi

    echo "Step 3 done: $(date)"
fi

# =============================================================================
# STEP 4: RENAME SEQUENCES
#
# Placed sequences → <ref_chrom>_RagTag  (unchanged, includes mt_RagTag)
# Unplaced contigs renamed based on classification:
#   matches mito_contig_names.txt → mt_N_RagTag  (unplaced mito fragments)
#   TELOMERIC                     → tel_unplaced_N_RagTag
#   REPETITIVE                    → rep_unplaced_N_RagTag
#   ALT_CHROM                     → alt_chrom_N_RagTag
#   UNIQUE                        → unplaced_N_RagTag
#
# Rename log records every old→new mapping for traceability
# =============================================================================
RENAMED_FA="${CLASS_DIR}/${SAMPLE}.renamed.fa"
RENAME_LOG="${CLASS_DIR}/rename_log.txt"

if [[ -f "$RENAMED_FA" && -s "$RENAMED_FA" ]]; then
    echo "Step 4 already done, skipping."
else
    echo "--- Step 4: Renaming sequences ---"

    # Placed chromosomes unchanged (includes mt_RagTag if mito scaffolded)
    seqkit grep -f "$REF_CHROM_LIST" "$SCAFFOLDS" \
        > "${CLASS_DIR}/placed_chroms.fa"
    N_PLACED_ACTUAL=$(grep -c '^>' "${CLASS_DIR}/placed_chroms.fa")
    echo "  Placed sequences extracted: $N_PLACED_ACTUAL"

    # Build rename map
    TEL_COUNT=0; REP_COUNT=0; ALT_COUNT=0; UNI_COUNT=0; MT_COUNT=0
    > "${CLASS_DIR}/rename_map.txt"

    if [[ -s "$CLASS_TSV" ]]; then
        while IFS=$'\t' read -r ctg len uniq density ld rd class; do
            [[ "$ctg" == "contig" ]] && continue

            # Strip _RagTag suffix RagTag added to get original contig name
            orig_name="${ctg%_RagTag}"

            # Check if this unplaced contig is a mito contig
            # that didn't scaffold (couldn't be placed on mt_RagTag)
            if grep -qx "$orig_name" "$MITO_NAMES" 2>/dev/null; then
                MT_COUNT=$(( MT_COUNT + 1 ))
                new_name="mt_${MT_COUNT}_RagTag"
            else
                case "$class" in
                    TELOMERIC)
                        TEL_COUNT=$(( TEL_COUNT + 1 ))
                        new_name="tel_unplaced_${TEL_COUNT}_RagTag"
                        ;;
                    REPETITIVE)
                        REP_COUNT=$(( REP_COUNT + 1 ))
                        new_name="rep_unplaced_${REP_COUNT}_RagTag"
                        ;;
                    ALT_CHROM)
                        ALT_COUNT=$(( ALT_COUNT + 1 ))
                        new_name="alt_chrom_${ALT_COUNT}_RagTag"
                        ;;
                    *)
                        UNI_COUNT=$(( UNI_COUNT + 1 ))
                        new_name="unplaced_${UNI_COUNT}_RagTag"
                        ;;
                esac
            fi
            echo -e "${ctg}\t${new_name}" >> "${CLASS_DIR}/rename_map.txt"
        done < "$CLASS_TSV"
    fi

    echo "  mt (unplaced mito) : $MT_COUNT"
    echo "  tel_unplaced       : $TEL_COUNT"
    echo "  rep_unplaced       : $REP_COUNT"
    echo "  alt_chrom          : $ALT_COUNT"
    echo "  unplaced           : $UNI_COUNT"

    # Apply rename map to unplaced contigs
    if [[ -s "${CLASS_DIR}/rename_map.txt" ]]; then
        awk 'NR==FNR { map[$1]=$2; next }
             /^>/ {
                 split(substr($0,2), a, " ")
                 key = a[1]
                 print ">" (key in map ? map[key] : key)
                 next
             }
             { print }' \
            "${CLASS_DIR}/rename_map.txt" \
            "$UNPLACED_RAW" \
            > "${CLASS_DIR}/unplaced_renamed.fa"
    else
        touch "${CLASS_DIR}/unplaced_renamed.fa"
    fi

    # Final assembly: placed + renamed unplaced
    cat \
        "${CLASS_DIR}/placed_chroms.fa" \
        "${CLASS_DIR}/unplaced_renamed.fa" \
        > "$RENAMED_FA"

    # Write rename log
    {
        echo "# Rename log: $SAMPLE — $(date)"
        echo ""
        echo "# Placed sequences (unchanged):"
        grep '^>' "${CLASS_DIR}/placed_chroms.fa" \
            | sed 's/>//' | awk '{print "  "$1" -> "$1}'
        echo ""
        echo "# Unplaced contigs:"
        if [[ -s "${CLASS_DIR}/rename_map.txt" ]]; then
            awk '{printf "  %-40s -> %s\n", $1, $2}' \
                "${CLASS_DIR}/rename_map.txt"
        else
            echo "  (none)"
        fi
    } | tee "$RENAME_LOG"

    # Report what happened to mito contigs
    MT_SCAFFOLDED=$(grep -c '^>mt_RagTag\|^>mt[0-9]*_RagTag' \
        "${CLASS_DIR}/placed_chroms.fa" 2>/dev/null || echo 0)
    echo ""
    echo "  Mito contig fate:"
    echo "    Scaffolded as mt_RagTag : $MT_SCAFFOLDED"
    echo "    Unplaced (renamed mt_N) : $MT_COUNT"
    if [[ "$MT_COUNT" -gt 0 ]]; then
        echo "    (These mito contigs could not be scaffolded against the"
        echo "     IPO323 mt reference — likely too diverged or too short"
        echo "     to anchor. They are retained as mt_N_RagTag.)"
    fi

    echo ""
    echo "  Total sequences in final assembly: $(grep -c '^>' "$RENAMED_FA")"
    echo "Step 4 done: $(date)"
fi

FINAL_FA="$RENAMED_FA"

# =============================================================================
# STEP 5: STRAIN ORIGIN CHECK
# Maps unplaced_* and alt_chrom_* against all strain references
# Uses longest single alignment block (most syntenic hit for small contigs)
# tel_unplaced and rep_unplaced excluded — repeat-rich, uninformative hits
# mt_* excluded — already classified as mito
#
# Output: strain_origin.tsv
#   contig | length | class | best_ref | longest_aln_bp | identity |
#   cov_pct | score | runner_up_ref | runner_up_score | expected_ref | call
# =============================================================================
ORIGIN_DIR="${SAMPLEDIR}/4_strain_origin"
mkdir -p "$ORIGIN_DIR"
ORIGIN_TSV="${ORIGIN_DIR}/strain_origin.tsv"

if [[ -f "$ORIGIN_TSV" ]]; then
    echo "Step 5 already done, skipping."
else
    echo "--- Step 5: Strain origin check ---"

    QUERY_FA="${ORIGIN_DIR}/query.fa"
    grep '^>' "$FINAL_FA" \
        | sed 's/>//' \
        | grep -E '^(unplaced_|alt_chrom_)' \
        > "${ORIGIN_DIR}/query_names.txt"

    NQUERY=$(wc -l < "${ORIGIN_DIR}/query_names.txt")
    echo "  Sequences to check: $NQUERY (unplaced + alt_chrom)"

    if [[ "$NQUERY" -eq 0 ]]; then
        echo "  No sequences to check."
        echo -e "contig\tlength\tclass\tbest_ref\tlongest_aln_bp\tidentity_pct\tcov_pct\tscore\trunner_up_ref\trunner_up_score\texpected_ref\tcall" \
            > "$ORIGIN_TSV"
    else
        seqkit grep -f "${ORIGIN_DIR}/query_names.txt" "$FINAL_FA" \
            > "$QUERY_FA"

        # All strain references (nuclear only, not the combined ones)
        mapfile -t ALL_REFS < <(find "$REF_DIR" -maxdepth 1 -name "*.fa" \
            ! -name "Zymoseptoria_tritici.MG2*" \
            | sort)

        echo "  References: ${#ALL_REFS[@]}"

        HITS_DIR="${ORIGIN_DIR}/hits"
        mkdir -p "$HITS_DIR"

        for REF_FA in "${ALL_REFS[@]}"; do
            REF_NAME=$(basename "$REF_FA")
            PAF_OUT="${HITS_DIR}/${REF_NAME%.fa}.paf"
            if [[ -f "$PAF_OUT" ]]; then
                echo "  Already mapped vs $REF_NAME, skipping."
                continue
            fi
            echo "  Mapping vs $REF_NAME ..."
            minimap2 \
                -x asm5 \
                -t "$SLURM_CPUS_PER_TASK" \
                --secondary=no \
                "$REF_FA" \
                "$QUERY_FA" \
                > "$PAF_OUT" \
                2>/dev/null
        done

        seqkit fx2tab -l -n "$QUERY_FA" \
            | awk '{print $1"\t"$2}' \
            > "${ORIGIN_DIR}/query_lengths.txt"

        echo -e "contig\tlength\tclass\tbest_ref\tlongest_aln_bp\tidentity_pct\tcov_pct\tscore\trunner_up_ref\trunner_up_score\texpected_ref\tcall" \
            > "$ORIGIN_TSV"

        awk -v id_thresh="$IDENTITY_THRESHOLD" \
            -v len_file="${ORIGIN_DIR}/query_lengths.txt" \
            -v expected="$EXPECTED_REF" '
        BEGIN {
            while ((getline line < len_file) > 0) {
                split(line, a, "\t"); seq_len[a[1]] = a[2]
            }
            close(len_file)
        }
        {
            ref_name = FILENAME
            sub(/.*\//, "", ref_name)
            sub(/\.paf$/, "", ref_name)
            ref_name = ref_name ".fa"

            qname=$1; qlen=$2; matches=$10; alnlen=$11
            identity = (alnlen > 0) ? (matches / alnlen) * 100 : 0
            if (identity < id_thresh) next

            key = qname SUBSEP ref_name
            query_len[qname] = qlen
            seen_refs[qname][ref_name] = 1

            # Keep longest single block per contig per reference
            if (!(key in best_aln) || alnlen > best_aln[key]) {
                best_aln[key]     = alnlen
                best_matches[key] = matches
            }
        }
        END {
            for (qname in query_len) {
                qlen     = query_len[qname]
                top_score = -1; top_ref = "."; top_id = 0
                top_cov = 0; top_aln = 0
                ru_ref = "."; ru_score = -1

                for (ref_name in seen_refs[qname]) {
                    key      = qname SUBSEP ref_name
                    identity = (best_aln[key]>0) ? (best_matches[key]/best_aln[key])*100 : 0
                    cov      = (qlen>0) ? (best_aln[key]/qlen)*100 : 0
                    score    = (identity/100) * (cov/100)

                    if (score > top_score) {
                        ru_ref = top_ref; ru_score = top_score
                        top_score = score; top_ref = ref_name
                        top_id = identity; top_cov = cov
                        top_aln = best_aln[key]
                    } else if (score > ru_score && ref_name != top_ref) {
                        ru_ref = ref_name; ru_score = score
                    }
                }

                if      (qname ~ /^alt_chrom_/) seq_type = "alt_chrom"
                else if (qname ~ /^unplaced_/)  seq_type = "unique_unplaced"
                else                            seq_type = "other"

                if (top_ref == ".") {
                    call = "NO_HIT"
                } else if (top_ref == expected) {
                    call = "EXPECTED"
                } else {
                    margin = top_score - (ru_score > 0 ? ru_score : 0)
                    if (margin >= 0.05)
                        call = "UNEXPECTED — best=" top_ref
                    else
                        call = "AMBIGUOUS — best=" top_ref \
                               " margin=" sprintf("%.3f", margin)
                }

                printf "%s\t%d\t%s\t%s\t%d\t%.2f\t%.2f\t%.4f\t%s\t%.4f\t%s\t%s\n",
                    qname, qlen, seq_type, top_ref, top_aln,
                    top_id, top_cov, top_score,
                    ru_ref, (ru_score>0 ? ru_score : 0),
                    expected, call
            }

            for (q in seq_len) {
                if (!(q in query_len)) {
                    t = (q ~ /^alt_chrom_/) ? "alt_chrom" : "unique_unplaced"
                    printf "%s\t%d\t%s\t.\t0\t0\t0\t0\t.\t0\t%s\tNO_HIT\n",
                        q, seq_len[q], t, expected
                }
            }
        }' "${HITS_DIR}"/*.paf >> "$ORIGIN_TSV"

        echo "  Strain origin summary:"
        awk 'NR>1 { split($12,a," "); counts[a[1]]++ }
             END{for(c in counts) printf "    %-15s: %d\n", c, counts[c]}' \
            "$ORIGIN_TSV"

        NUNEXPECTED=$(awk 'NR>1 && $12~/UNEXPECTED/' "$ORIGIN_TSV" | wc -l)
        if [[ "$NUNEXPECTED" -gt 0 ]]; then
            echo "  WARNING: $NUNEXPECTED contig(s) with unexpected strain origin:"
            awk 'NR>1 && $12~/UNEXPECTED/ {
                printf "    %-35s best=%-20s id=%.1f%% cov=%.1f%%\n",
                    $1, $4, $6, $7
            }' "$ORIGIN_TSV"
        fi
    fi

    echo "Step 5 done: $(date)"
fi

# =============================================================================
# STEP 6: REPORT
# =============================================================================
REPORT_DIR="${SAMPLEDIR}/5_report"
mkdir -p "$REPORT_DIR"

REPORT_TXT="${REPORT_DIR}/${SAMPLE}_assembly_report.txt"
REPORT_TSV="${REPORT_DIR}/${SAMPLE}_assembly_summary.tsv"

echo "--- Step 6: Generating report ---"

N_FINAL_PLACED=$(grep '^>' "$FINAL_FA" | sed 's/>//' \
    | grep -c -Ff "$REF_CHROM_LIST" || echo 0)
N_FINAL_MT=$(grep -c '^>mt'            "$FINAL_FA" || echo 0)
N_FINAL_TEL=$(grep -c '^>tel_unplaced' "$FINAL_FA" || echo 0)
N_FINAL_REP=$(grep -c '^>rep_unplaced' "$FINAL_FA" || echo 0)
N_FINAL_ALT=$(grep -c '^>alt_chrom'    "$FINAL_FA" || echo 0)
N_FINAL_UNI=$(grep -c '^>unplaced_'    "$FINAL_FA" || echo 0)

# All bp values as integers via awk to avoid seqkit formatting issues
BP_PLACED=$(seqkit grep -f "$REF_CHROM_LIST" "$FINAL_FA" \
    | seqkit stats -T - 2>/dev/null \
    | awk 'NR==2{gsub(/,/,"",$5); print $5+0}' || echo 0)

BP_MITO_FINAL=0
if [[ "$N_FINAL_MT" -gt 0 ]]; then
    BP_MITO_FINAL=$(grep '^>mt' "$FINAL_FA" | sed 's/>//' \
        | seqkit grep -f /dev/stdin "$FINAL_FA" \
        | seqkit stats -T - 2>/dev/null \
        | awk 'NR==2{gsub(/,/,"",$5); print $5+0}' || echo 0)
fi

# Ensure all count variables are clean integers
N_HIFIASM=$(( N_HIFIASM + 0 ))
N_MITO=$(( N_MITO + 0 ))
N_NUCLEAR=$(( N_NUCLEAR + 0 ))
N_PLACED=$(( N_PLACED + 0 ))
N_UNPLACED=$(( N_UNPLACED + 0 ))
BP_HIFIASM=$(echo "$BP_HIFIASM" | awk '{gsub(/,/,""); print $1+0}')
BP_NUCLEAR=$(echo "$BP_NUCLEAR" | awk '{gsub(/,/,""); print $1+0}')
BP_MITO=$(echo "$BP_MITO"       | awk '{gsub(/,/,""); print $1+0}')
BP_SCAFFOLDS=$(echo "$BP_SCAFFOLDS" | awk '{gsub(/,/,""); print $1+0}')

NGAPS=$(grep -v '^>' "$FINAL_FA" \
    | tr '\n' ' ' \
    | grep -o 'N\+' \
    | wc -l \
    | awk '{print $1+0}')

# Missing chromosomes vs strain reference only (not mito)
STRAIN_CHROMS=$(grep '^>' "$REFERENCE" | sed 's/>//; s/ .*//' | sort)
PLACED_CHROMS=$(grep '^>' "$FINAL_FA" \
    | sed 's/>//' \
    | grep -Ff "$REF_CHROM_LIST" \
    | sed 's/_RagTag$//' \
    | sort -u)
MISSING_CHROMS=$(comm -23 \
    <(echo "$STRAIN_CHROMS") \
    <(echo "$PLACED_CHROMS") || echo "")
N_MISSING=$(echo "$MISSING_CHROMS" | grep -c '[^[:space:]]' || echo 0)

NCONTAM=$(awk 'NR>1 && $12~/UNEXPECTED/' "$ORIGIN_TSV" 2>/dev/null \
    | wc -l | awk '{print $1+0}')

{
echo "======================================================"
echo "ASSEMBLY REPORT: $SAMPLE"
echo "Generated: $(date)"
echo "======================================================"
echo ""
echo "=== STEP SUMMARY ==="
printf "  %-30s %6d contigs  %12d bp\n" \
    "Hifiasm output:" "$N_HIFIASM" "$BP_HIFIASM"
printf "  %-30s %6d contigs  %12d bp  |  %d mito (%d bp)\n" \
    "After mito removal:" "$N_NUCLEAR" "$BP_NUCLEAR" "$N_MITO" "$BP_MITO"
printf "  %-30s %6d placed   %12d bp  |  %d unplaced\n" \
    "After RagTag:" "$N_PLACED" "$BP_SCAFFOLDS" "$N_UNPLACED"
echo ""

echo "=== SEQUENCE COMPOSITION ==="
printf "  %-25s %d\n" "Nuclear scaffolds:"  "$N_FINAL_PLACED"
printf "  %-25s %d  (%d bp)\n" "Mito (mt_RagTag):" "$N_FINAL_MT" "$BP_MITO_FINAL"
printf "  %-25s %d\n" "tel_unplaced:"       "$N_FINAL_TEL"
printf "  %-25s %d\n" "rep_unplaced:"       "$N_FINAL_REP"
printf "  %-25s %d\n" "alt_chrom:"          "$N_FINAL_ALT"
printf "  %-25s %d\n" "unplaced:"           "$N_FINAL_UNI"
echo "  N-gaps in scaffolds: $NGAPS"
echo ""

if [[ -s "$CLASS_TSV" && $(wc -l < "$CLASS_TSV") -gt 1 ]]; then
    echo "=== UNPLACED CONTIG DETAILS ==="
    printf "  %-35s %8s %10s %10s %10s %10s %12s\n" \
        "name" "length" "uniqueness" "telo/kb" "left_telo" "right_telo" "class"
    awk 'NR>1 {
        printf "  %-35s %8d %10s %10s %10s %10s %12s\n",
            $1, $2, $3, $4, $5, $6, $7
    }' "$CLASS_TSV"
    echo ""
fi

echo "=== STRAIN ORIGIN CHECK ==="
if [[ -f "$ORIGIN_TSV" && $(wc -l < "$ORIGIN_TSV") -gt 1 ]]; then
    printf "  %-35s %-15s %-20s %8s %8s %s\n" \
        "contig" "class" "best_ref" "identity" "cov%" "call"
    awk 'NR>1 {
        printf "  %-35s %-15s %-20s %8.1f %8.1f %s\n",
            $1, $3, $4, $6, $7, $12
    }' "$ORIGIN_TSV"
else
    echo "  No unplaced/alt_chrom contigs to check"
fi
echo ""

echo "=== MISSING CHROMOSOMES ==="
if [[ -z "$MISSING_CHROMS" ]]; then
    echo "  None — all reference chromosomes represented"
else
    echo "  MISSING:"
    echo "$MISSING_CHROMS" | while read -r c; do
        len=$(awk -v ch="$c" '$1==ch{print $2}' \
            "${REFERENCE}.fai" 2>/dev/null || echo "?")
        echo "    $c  ($len bp)"
    done
fi
echo ""

echo "=== ASSEMBLY STATISTICS ==="
printf "  %-20s %8s %14s %10s %10s %8s\n" \
    "category" "n_seqs" "total_bp" "N50_bp" "largest_bp" "n_gaps"

SCAFF_STATS=$(seqkit grep -f "$REF_CHROM_LIST" "$FINAL_FA" \
    | seqkit stats -T - \
    | awk 'NR==2{print $4"\t"$5"\t"$13"\t"$8}' 2>/dev/null \
    || echo "?\t?\t?\t?")
printf "  %-20s %8d %14s %10s %10s %8d\n" \
    "Nuclear scaffolds" "$N_FINAL_PLACED" \
    "$(echo "$SCAFF_STATS" | cut -f2)" \
    "$(echo "$SCAFF_STATS" | cut -f3)" \
    "$(echo "$SCAFF_STATS" | cut -f4)" \
    "$NGAPS"

N_ALL_UNP=$(( N_FINAL_TEL + N_FINAL_REP + N_FINAL_ALT + N_FINAL_UNI ))
[[ "$N_ALL_UNP" -gt 0 ]] && \
    printf "  %-20s %8d\n" "Unplaced (all)" "$N_ALL_UNP"
[[ "$N_FINAL_MT" -gt 0 ]] && \
    printf "  %-20s %8d %14d\n" "Mito" "$N_FINAL_MT" "$BP_MITO_FINAL"

echo ""
echo "======================================================"
} | tee "$REPORT_TXT"

# Machine-readable TSV
echo -e "sample\tn_hifiasm\tbp_hifiasm\tn_mito_removed\tbp_mito_removed\tn_nuclear\tbp_nuclear\tn_placed\tbp_placed\tn_unplaced\tn_mt_final\tbp_mt_final\tn_tel\tn_rep\tn_alt_chrom\tn_unique_unplaced\tn_gaps\tn_missing_chroms\tn_unexpected_origin" \
    > "$REPORT_TSV"

printf "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n" \
    "$SAMPLE" \
    "$N_HIFIASM"  "$BP_HIFIASM" \
    "$N_MITO"     "$BP_MITO" \
    "$N_NUCLEAR"  "$BP_NUCLEAR" \
    "$N_PLACED"   "$BP_PLACED" \
    "$N_UNPLACED" \
    "$N_FINAL_MT" "$BP_MITO_FINAL" \
    "$N_FINAL_TEL" "$N_FINAL_REP" "$N_FINAL_ALT" "$N_FINAL_UNI" \
    "$NGAPS" "$N_MISSING" "$NCONTAM" \
    >> "$REPORT_TSV"

echo ""
echo "======================================================"
echo "Finished  : $SAMPLE"
echo "Assembly  : $FINAL_FA"
echo "Report    : $REPORT_TXT"
echo "TSV       : $REPORT_TSV"
echo "End time  : $(date)"
echo "======================================================"