#!/bin/bash
#SBATCH --job-name=plink_pca_calculate
#SBATCH --account=def-barrett
#SBATCH --time=00-01:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/plink_pca_calculate_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
PLINK_INPUT="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data"
INPUT_PREFIX="phyps2e_all_maf_filtered_nomiss"  
PCA_OUTPUT="${PLINK_INPUT}/pca_output"
NTHREADS="8"

# Load required modules
module load StdEnv/2020
module load plink/1.9b_6.21-x86_64

# Create output directory
mkdir -p "$PCA_OUTPUT"

# Change to the input directory
cd "$PLINK_INPUT"

# Run PCA
plink --bfile "$INPUT_PREFIX" --pca --out "$PCA_OUTPUT/pca" --allow-extra-chr

echo "PCA calculation completed. Results saved in $PCA_OUTPUT"
