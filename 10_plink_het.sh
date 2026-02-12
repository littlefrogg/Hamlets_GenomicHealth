#!/bin/bash
#SBATCH --job-name=plink_het
#SBATCH --account=def-barrett
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/plink_het_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
INPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/ld_pruned"
INPUT_PREFIX="phyps2e_ld_pruned"
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/het"
OUTPUT_PREFIX="phyps2e_het"
R_LIBS_USER="$HOME/R/library"  # Set a user-specific R library location
NTHREADS="8"

# Load required modules
module load StdEnv/2020
module load plink/1.9b_6.21-x86_64

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Change to the input directory
cd "$INPUT_DIR"

# Calculate heterozygosity
echo "Calculating heterozygosity..."
plink --bfile "$INPUT_PREFIX" \
      --het \
      --out "${OUTPUT_DIR}/${OUTPUT_PREFIX}" \
      --allow-extra-chr \
      --threads "$NTHREADS"

echo "Heterozygosity calculation completed. Results are saved in $OUTPUT_DIR"

# Calculate summary statistics and create a plot
module load StdEnv/2023
module load r/4.4.0

echo "Calculating summary statistics and creating a plot..."
Rscript - << EOF
# Set user library path
.libPaths(c("$R_LIBS_USER", .libPaths()))

# Load required libraries
library(ggplot2)

# Read the heterozygosity output
het_data <- read.table("${OUTPUT_DIR}/${OUTPUT_PREFIX}.het", header=TRUE)

# Calculate F coefficient (inbreeding coefficient)
het_data\$F <- (het_data\$O.HOM. - het_data\$E.HOM.) / (het_data\$N.NM. - het_data\$E.HOM.)

# Calculate summary statistics
summary_stats <- summary(het_data\$F)
sd_F <- sd(het_data\$F)

# Write summary statistics to file
sink("${OUTPUT_DIR}/${OUTPUT_PREFIX}_summary.txt")
cat("Summary Statistics for F (Inbreeding Coefficient):\n")
print(summary_stats)
cat("\nStandard Deviation of F:", sd_F, "\n")
sink()

# Create a histogram of F values
p <- ggplot(het_data, aes(x=F)) +
  geom_histogram(binwidth=0.01, fill="skyblue", color="black") +
  theme_minimal() +
  labs(title="Distribution of Inbreeding Coefficients",
       x="Inbreeding Coefficient (F)",
       y="Count")

# Save the plot
ggsave("${OUTPUT_DIR}/${OUTPUT_PREFIX}_histogram.png", plot=p, width=10, height=6, dpi=300)

cat("Summary statistics and plot have been saved in ${OUTPUT_DIR}\n")
EOF

echo "Heterozygosity analysis, summary statistics calculation, and plotting completed."
