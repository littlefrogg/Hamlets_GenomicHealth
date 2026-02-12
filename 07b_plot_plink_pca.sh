#!/bin/bash
#SBATCH --job-name=plink_pca_plot
#SBATCH --account=def-barrett
#SBATCH --time=00-00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/plink_pca_plot_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
PCA_OUTPUT="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/pca_output"
R_LIBS_USER="$HOME/R/library"  
# Load required modules
module load r/4.4.0

# Plot the first two principal components using R and ggplot2
echo "Generating PCA plot..."
Rscript - << EOF
# Set user library path
.libPaths(c("$R_LIBS_USER", .libPaths()))

# Load required packages
library(ggplot2)
library(readr)
library(dplyr)

# Load PCA results
pca_data <- read_table(file.path("$PCA_OUTPUT", "pca.eigenvec"), col_names = FALSE)
colnames(pca_data) <- c("FID", "IID", paste0("PC", 1:(ncol(pca_data) - 2)))

# Plot PC1 vs PC2
ggplot(pca_data, aes(x = PC1, y = PC2)) +
  geom_point(size = 2, alpha = 0.8) +
  theme_minimal() +
  labs(
    title = "PCA of Hamlet Fish SNP Data",
    x = "Principal Component 1",
    y = "Principal Component 2"
  )

# Save the plot
ggsave(filename = file.path("$PCA_OUTPUT", "pca_plot_PC1_PC2.png"), width = 8, height = 6)

EOF
