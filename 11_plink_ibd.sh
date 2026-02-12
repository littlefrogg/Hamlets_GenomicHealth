#!/bin/bash
#SBATCH --job-name=plink_ibd
#SBATCH --account=def-barrett
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/plink_ibd_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
INPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/ld_pruned"
INPUT_PREFIX="phyps2e_ld_pruned"
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/ibd"
OUTPUT_PREFIX="phyps2e_ibd"
R_LIBS_USER="$HOME/R/library"  # Set a user-specific R library location
NTHREADS="8"

# IBD parameters
MAF="0.05"          # Minor allele frequency threshold
MIND="0.1"          # Maximum per-individual missing rate
GENO="0.1"          # Maximum per-SNP missing rate
HWE="0.001"         # Hardy-Weinberg equilibrium p-value threshold

# Load required modules
module load StdEnv/2020
module load plink/1.9b_6.21-x86_64

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Change to the input directory
cd "$INPUT_DIR"

# Perform IBD analysis
echo "Performing IBD analysis..."
plink --bfile "$INPUT_PREFIX" \
      --maf "$MAF" \
      --mind "$MIND" \
      --geno "$GENO" \
      --hwe "$HWE" \
      --genome \
      --out "${OUTPUT_DIR}/${OUTPUT_PREFIX}" \
      --allow-extra-chr \
      --threads "$NTHREADS"

echo "IBD analysis completed. Results are saved in $OUTPUT_DIR"

# Calculate summary statistics and create plots
module load StdEnv/2023
module load r/4.4.0

echo "Calculating summary statistics and creating plots..."
Rscript - << EOF
# Set user library path
.libPaths(c("$R_LIBS_USER", .libPaths()))

# Load required libraries
library(ggplot2)
library(dplyr)

# Read the IBD output
ibd_data <- read.table("${OUTPUT_DIR}/${OUTPUT_PREFIX}.genome", header=TRUE)

# Calculate summary statistics
summary_stats <- summary(ibd_data\$PI_HAT)
sd_PI_HAT <- sd(ibd_data\$PI_HAT)

# Write summary statistics to file
sink("${OUTPUT_DIR}/${OUTPUT_PREFIX}_summary.txt")
cat("Summary Statistics for PI_HAT (Proportion IBD):\n")
print(summary_stats)
cat("\nStandard Deviation of PI_HAT:", sd_PI_HAT, "\n")
sink()

# Create a histogram of PI_HAT values
p1 <- ggplot(ibd_data, aes(x=PI_HAT)) +
  geom_histogram(binwidth=0.01, fill="skyblue", color="black") +
  theme_minimal() +
  labs(title="Distribution of Proportion IBD (PI_HAT)",
       x="Proportion IBD (PI_HAT)",
       y="Count")

# Save the histogram
ggsave("${OUTPUT_DIR}/${OUTPUT_PREFIX}_histogram.png", plot=p1, width=10, height=6, dpi=300)

# Create a scatterplot of Z0 vs Z1
p2 <- ggplot(ibd_data, aes(x=Z0, y=Z1, color=PI_HAT)) +
  geom_point(alpha=0.6) +
  theme_minimal() +
  scale_color_viridis_c() +
  labs(title="IBD Components: Z0 vs Z1",
       x="Z0 (Proportion of IBD=0)",
       y="Z1 (Proportion of IBD=1)",
       color="PI_HAT")

# Save the scatterplot
ggsave("${OUTPUT_DIR}/${OUTPUT_PREFIX}_z0_vs_z1.png", plot=p2, width=10, height=8, dpi=300)

# Identify pairs with high IBD (e.g., PI_HAT > 0.1875, which suggests up to 3rd degree relatives)
high_ibd_pairs <- ibd_data %>%
  filter(PI_HAT > 0.1875) %>%
  select(FID1, IID1, FID2, IID2, PI_HAT) %>%
  arrange(desc(PI_HAT))

# Write high IBD pairs to file
write.table(high_ibd_pairs, file="${OUTPUT_DIR}/${OUTPUT_PREFIX}_high_ibd_pairs.txt", 
            row.names=FALSE, quote=FALSE, sep="\t")

cat("Summary statistics and plots have been saved in ${OUTPUT_DIR}\n")
EOF

echo "IBD analysis, summary statistics calculation, and plotting completed."
