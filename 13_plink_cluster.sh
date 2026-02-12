#!/bin/bash
#SBATCH --job-name=plink_cluster
#SBATCH --account=def-barrett
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/plink_cluster_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
INPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data"
INPUT_PREFIX="phyps2e_all_maf_filtered"
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/cluster"
OUTPUT_PREFIX="phyps2e_cluster"
NTHREADS="8"

# Cluster analysis parameters
K_MIN="1"
K_MAX="10"  # Set this to a high value, the script will stop when clustering fails

# Load required modules
module load StdEnv/2020
module load plink/1.9b_6.21-x86_64

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Change to the input directory
cd "$INPUT_DIR"

# Perform cluster analysis for different K values
echo "Performing cluster analysis..."
max_k=0
for K in $(seq $K_MIN $K_MAX); do
    echo "Analyzing for K = $K"
    plink --bfile "$INPUT_PREFIX" \
          --cluster \
          --K "$K" \
          --ppc 0.05 \
          --mds-plot 4 \
          --out "${OUTPUT_DIR}/${OUTPUT_PREFIX}_K${K}" \
          --allow-extra-chr \
          --threads "$NTHREADS"
    
    # Check if clustering was successful
    if grep -q "Error: No cluster merges possible." "${OUTPUT_DIR}/${OUTPUT_PREFIX}_K${K}.log"; then
        echo "Clustering failed at K = $K"
        break
    else
        max_k=$K
    fi
done

echo "Maximum successful K value: $max_k"
echo "Cluster analysis completed. Results are saved in $OUTPUT_DIR"

# Save the max_k value for the plotting script
echo "$max_k" > "${OUTPUT_DIR}/max_k.txt"

echo "PLINK clustering completed successfully."

