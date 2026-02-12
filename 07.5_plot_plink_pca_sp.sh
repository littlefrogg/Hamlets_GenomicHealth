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
library(stringr)
library(paletteer)
library(ggthemes)

# Load PCA results
pca_data <- read_table(file.path("$PCA_OUTPUT", "pca.eigenvec"), col_names = FALSE)
colnames(pca_data) <- c("FID", "IID", paste0("PC", 1:(ncol(pca_data) - 2)))

# Extract species code from the IID column
# This uses a negative index to get the three characters before the last three
pca_data <- pca_data %>%
  mutate(species_code = str_sub(IID, -6, -4))

# Define the species codes and names
species_map <- data.frame(
  species_code = c("pue", "uni", "ind", "nig", "gut", "abe", "tan", "aff", "chl", "gum", "ran", "atl", "cas", "eco", "gem", "flo", "pro", "may", "lib"),
  species_name = c("puella", "unicolor", "indigo", "nigricans", "guttavarius", "aberrans", "Hypoplectrus sp. 1", "affinis", "chlorurus", "gummigutta", "randallorum", "atlahua", "castroaguirrei", "ecosur", "gemma", "floridae", "providencianus", "maya", "liberte")
)

# Merge the PCA data with the species map based on the 'species_code' column
pca_data_merged <- left_join(pca_data, species_map, by = "species_code")

# Check the merged data for sanity
if (nrow(pca_data_merged) != nrow(pca_data)) {
  stop("Merging failed. The number of rows in the merged data does not match the PCA data.")
}
if ("species_name" %in% names(pca_data_merged) == FALSE) {
  stop("The 'species_name' column was not found in the merged data. Check the species_map data frame.")
}

# Plot PC1 vs PC2, with points colored by species name
ggplot(pca_data_merged, aes(x = PC1, y = PC2, color = species_name)) +
  geom_point(size = 2, alpha = 0.8) +
  theme_minimal() +
  labs(
    title = "PCA of Hamlet Fish SNP Data (Color-coded by Species)",
    x = "Principal Component 1",
    y = "Principal Component 2",
    color = "Species" # Label for the color legend
  ) +
  # Apply the Tableau_20 discrete color palette
  scale_color_paletteer_d("ggthemes::Tableau_20") +
  theme(legend.position = "right")

# Save the plot
ggsave(filename = file.path("$PCA_OUTPUT", "pca_plot_PC1_PC2_by_species.png"), width = 10, height = 8)

EOF
echo "PCA plot generation completed. The plot is saved as pca_plot_PC1_PC2_by_species.png"
