#!/bin/bash
#SBATCH --job-name=vcf_to_plink
#SBATCH --account=def-barrett
#SBATCH --time=00-04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/vcf_to_plink_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
VCF_INPUT="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/phyps2e_all_maf_filtered.vcf.gz"
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data"
PLINK_PREFIX="${OUTPUT_DIR}/phyps2e_all_maf_filtered"
NTHREADS="8"

# Load required modules
module load StdEnv/2020
module load plink/1.9b_6.21-x86_64

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Convert VCF to PLINK format
echo "Converting VCF to PLINK format..."
plink --vcf "$VCF_INPUT" --make-bed --out "$PLINK_PREFIX" --threads "$NTHREADS" --allow-extra-chr

echo "Output files:"
ls -lh "${PLINK_PREFIX}".*
