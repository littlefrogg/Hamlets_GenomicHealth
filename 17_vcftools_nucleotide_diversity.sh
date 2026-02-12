#!/bin/bash
#SBATCH --job-name=vcftools_nuc_div
#SBATCH --account=def-barrett
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/vcftools_nuc_div_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
INPUT_VCF="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/phyps2e_all_maf_filtered.vcf.gz"
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/vcftools_phyps2e"
OUTPUT_PREFIX="phyps2e_nucleotide_diversity"
WINDOW_SIZE="50000"  # 50kb window size
STEP_SIZE="10000"    # 10kb step size

# Load required modules
module load vcftools/0.1.16

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Calculate nucleotide diversity
echo "Calculating nucleotide diversity..."
vcftools --gzvcf "$INPUT_VCF" \
         --site-pi \
         --out "${OUTPUT_DIR}/${OUTPUT_PREFIX}" \
         --keep-INFO-all

# Calculate nucleotide diversity with sliding windows
echo "Calculating nucleotide diversity with sliding windows..."
vcftools --gzvcf "$INPUT_VCF" \
         --window-pi "$WINDOW_SIZE" \
         --window-pi-step "$STEP_SIZE" \
         --out "${OUTPUT_DIR}/${OUTPUT_PREFIX}_sliding" \
         --keep-INFO-all

echo "Nucleotide diversity calculation completed. Results are saved in $OUTPUT_DIR"

