#!/bin/bash
#SBATCH --job-name=plink_hwe
#SBATCH --account=def-barrett
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/plink_hwe_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
INPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data"
INPUT_PREFIX="phyps2e_all_maf_filtered"
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/hwe"
OUTPUT_PREFIX="phyps2e_hwe"
R_LIBS_USER="$HOME/R/library"  # Set a user-specific R library location
NTHREADS="8"

# HWE parameters
HWE_THRESHOLD="0.00001"  # Significance threshold for HWE test (adjust as needed)

# Load required modules
module load StdEnv/2020
module load plink/1.9b_6.21-x86_64

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Change to the input directory
cd "$INPUT_DIR"

# Perform HWE test
echo "Performing Hardy-Weinberg Equilibrium test..."
plink --bfile "$INPUT_PREFIX" \
      --hardy \
      --out "${OUTPUT_DIR}/${OUTPUT_PREFIX}" \
      --allow-extra-chr \
      --threads "$NTHREADS"

echo "HWE test completed. Results are saved in $OUTPUT_DIR"

