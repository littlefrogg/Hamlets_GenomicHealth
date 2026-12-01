#!/bin/bash
#SBATCH --job-name=plink_ld_prune
#SBATCH --account=def-barrett
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/plink_ld_prune_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
INPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data"
INPUT_PREFIX="phyps2e_all_maf_filtered"
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/ld_pruned"
OUTPUT_PREFIX="phyps2e_ld_pruned"
NTHREADS="8"

# LD pruning parameters
WINDOW_SIZE="50"    # Number of SNPs to shift the window at each step
STEP_SIZE="10"       # Number of SNPs to include in each window
R2_THRESHOLD="0.1"  # R-squared threshold for LD pruning

# Load required modules
module load StdEnv/2020
module load plink/1.9b_6.21-x86_64

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Change to the input directory
cd "$INPUT_DIR"

# Perform LD pruning
echo "Performing LD pruning..."
plink --bfile "$INPUT_PREFIX" \
      --indep-pairwise "$WINDOW_SIZE" "$STEP_SIZE" "$R2_THRESHOLD" \
      --out "${OUTPUT_DIR}/${OUTPUT_PREFIX}" \
      --allow-extra-chr \
      --threads "$NTHREADS"

# Extract the pruned SNPs
echo "Extracting pruned SNPs..."
plink --bfile "$INPUT_PREFIX" \
      --extract "${OUTPUT_DIR}/${OUTPUT_PREFIX}.prune.in" \
      --make-bed \
      --out "${OUTPUT_DIR}/${OUTPUT_PREFIX}" \
      --allow-extra-chr \
      --threads "$NTHREADS"

echo "LD pruning completed. Pruned files are saved in $OUTPUT_DIR"
