#!/bin/bash
#SBATCH --job-name=plink_ibc
#SBATCH --account=def-barrett
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/plink_ibc_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
INPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/ld_pruned"
INPUT_PREFIX="phyps2e_ld_pruned"
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/ibc"
OUTPUT_PREFIX="phyps2e_ibc"
R_LIBS_USER="$HOME/R/library"  # Set a user-specific R library location
NTHREADS="8"

# Load required modules
module load StdEnv/2020
module load plink/1.9b_6.21-x86_64

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Change to the input directory
cd "$INPUT_DIR"

# Calculate inbreeding coefficients
echo "Calculating inbreeding coefficients..."
plink --bfile "$INPUT_PREFIX" \
      --ibc \
      --out "${OUTPUT_DIR}/${OUTPUT_PREFIX}" \
      --allow-extra-chr \
      --threads "$NTHREADS"

echo "Inbreeding coefficient calculation completed. Results are saved in $OUTPUT_DIR"

# Calculate summary statistics and create a plot
module load StdEnv/2023
module load r/4.4.0

echo "Calculating summary statistics and creating a plot..."
Rscript - << EOF
# Set user library path
.libPaths(c("$R_LIBS_USER", .libPaths()))

# Load required libraries
library(ggplot2)

# Read the inbreeding coefficient output
ibc_data <- read.table("${OUTPUT_DIR}/${OUTPUT_PREFIX}.ibc", header=TRUE)

# Calculate summary statistics for Fhat1
summary_stats_Fhat1 <- summary(ibc_data\$Fhat1)
sd_Fhat1 <- sd(ibc_data\$Fhat1)

# Write summary statistics to file
sink("${OUTPUT_DIR}/${OUTPUT_PREFIX}_summary.txt")
cat("Summary Statistics for Fhat1 (Inbreeding Coefficient):\n")
print(summary_stats_Fhat1)
cat("\nStandard Deviation of Fhat1:", sd_Fhat1, "\n")
sink()

# Create a histogram of Fhat1 values
p <- ggplot(ibc_data, aes(x=Fhat1)) +
  geom_histogram(binwidth=0.01, fill="skyblue", color="black") +
  theme_minimal() +
  labs(title="Distribution of Inbreeding Coefficients (Fhat1)",
       x="Inbreeding Coefficient (Fhat1)",
       y="Count")

# Save the plot
ggsave("${OUTPUT_DIR}/${OUTPUT_PREFIX}_histogram.png", plot=p, width=10, height=6, dpi=300)

cat("Summary statistics and plot have been saved in ${OUTPUT_DIR}\n")
EOF

echo "Inbreeding coefficient analysis, summary statistics calculation, and plotting completed."
