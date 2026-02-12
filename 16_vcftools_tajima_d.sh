#!/bin/bash
#SBATCH --job-name=vcftools_tajima_d
#SBATCH --account=def-barrett
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/vcftools_tajima_d_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
INPUT_VCF="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/phyps2e_all_maf_filtered.vcf.gz"
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/vcftools_phyps2e"
OUTPUT_PREFIX="phyps2e_tajima_d"
WINDOW_SIZE="50000"  # 50kb window size
STEP_SIZE="10000"    # 10kb step size

# Load required modules
module load vcftools/0.1.16

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Calculate Tajima's D
echo "Calculating Tajima's D..."
vcftools --gzvcf "$INPUT_VCF" \
         --TajimaD "$WINDOW_SIZE" \
         --out "${OUTPUT_DIR}/${OUTPUT_PREFIX}" \
         --keep-INFO-all

echo "Tajima's D calculation completed. Results are saved in $OUTPUT_DIR"

# Calculate summary statistics and create a plot
module load StdEnv/2023
module load r/4.4.0

echo "Calculating summary statistics and creating a plot..."
Rscript - << EOF
# Set user library path
.libPaths(c("$R_LIBS_USER", .libPaths()))

# Load required libraries
library(ggplot2)

# Read the Tajima's D output
tajima_d_data <- read.table("${OUTPUT_DIR}/${OUTPUT_PREFIX}.Tajima.D", header=TRUE)

# Filter out NA values which can occur in windows with no data
tajima_d_data_clean <- na.omit(tajima_d_data)

# Calculate summary statistics for Tajima's D
summary_stats <- summary(tajima_d_data_clean\$TajimaD)
sd_tajima_d <- sd(tajima_d_data_clean\$TajimaD)

# Write summary statistics to file
sink("${OUTPUT_DIR}/${OUTPUT_PREFIX}_summary.txt")
cat("Summary Statistics for Tajima's D:\n")
print(summary_stats)
cat("\nStandard Deviation of Tajima's D:", sd_tajima_d, "\n")
sink()

# Create a histogram of Tajima's D values
p_hist <- ggplot(tajima_d_data_clean, aes(x=TajimaD)) +
  geom_histogram(binwidth=0.5, fill="coral", color="black", alpha=0.7) +
  theme_minimal() +
  labs(title="Distribution of Tajima's D",
       x="Tajima's D",
       y="Count")

# Create a plot of Tajima's D across genomic positions
p_genomic <- ggplot(tajima_d_data_clean, aes(x=BIN_START, y=TajimaD)) +
  geom_point(alpha=0.6, color="blue") +
  geom_hline(yintercept=0, linetype="dashed", color="red") +
  theme_minimal() +
  labs(title="Tajima's D Across Genomic Positions",
       x="Genomic Position (start of window)",
       y="Tajima's D")

# Save the plots
ggsave("${OUTPUT_DIR}/${OUTPUT_PREFIX}_histogram.png", plot=p_hist, width=10, height=6, dpi=300)
ggsave("${OUTPUT_DIR}/${OUTPUT_PREFIX}_genomic_plot.png", plot=p_genomic, width=12, height=6, dpi=300)

cat("Summary statistics and plots have been saved in ${OUTPUT_DIR}\n")
EOF

echo "Tajima's D analysis, summary statistics calculation, and plotting completed."
