#!/bin/bash
#SBATCH --job-name=plink_allele_freq
#SBATCH --account=def-barrett
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/plink_allele_freq_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
INPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data"
INPUT_PREFIX="phyps2e_all_maf_filtered"
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/allele_freq"
OUTPUT_PREFIX="phyps2e_allele_freq"
NTHREADS="8"

# Load required modules
module load StdEnv/2020
module load plink/1.9b_6.21-x86_64

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Change to the input directory
cd "$INPUT_DIR"

# Calculate allele frequencies
echo "Calculating allele frequencies..."
plink --bfile "$INPUT_PREFIX" \
      --freq \
      --out "${OUTPUT_DIR}/${OUTPUT_PREFIX}" \
      --allow-extra-chr \
      --threads "$NTHREADS"

echo "Allele frequency calculation completed. Results are saved in ${OUTPUT_DIR}/${OUTPUT_PREFIX}.frq"

# Optional: Generate a summary of allele frequencies
echo "Generating allele frequency summary..."
awk 'NR>1 {print $5}' "${OUTPUT_DIR}/${OUTPUT_PREFIX}.frq" | \
    sort -n | \
    awk '
    BEGIN {
        min=1; max=0; sum=0; count=0;
    }
    {
        if($1<min) min=$1;
        if($1>max) max=$1;
        sum+=$1;
        count++;
    }
    END {
        print "Min MAF:", min;
        print "Max MAF:", max;
        print "Mean MAF:", sum/count;
        print "Number of SNPs:", count;
    }' > "${OUTPUT_DIR}/${OUTPUT_PREFIX}_summary.txt"

echo "Allele frequency summary saved in ${OUTPUT_DIR}/${OUTPUT_PREFIX}_summary.txt"

echo "Allele frequency analysis completed."
