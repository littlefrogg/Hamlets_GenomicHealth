#!/bin/bash
#SBATCH --job-name=plink_ibc_plot
#SBATCH --account=def-barrett
#SBATCH --time=00:10:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/plink_ibc_plot_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/ibc"
OUTPUT_PREFIX="phyps2e_ibc"
R_LIBS_USER="$HOME/R/library"  # Set a user-specific R library location

# Load required modules
module load StdEnv/2023
module load r/4.4.0

echo "Creating Fhat1 plot from existing IBC data..."
Rscript - << EOF
# Ensure necessary R packages are installed and loaded
# If you get an error, uncomment and run the following line in an interactive R session:
# install.packages(c("ggplot2", "stringr", "dplyr"), repos="https://cran.r-project.org")
.libPaths(c("$R_LIBS_USER", .libPaths()))
library(ggplot2)
library(stringr)
library(dplyr)

# Read the inbreeding coefficient output
ibc_data <- read.table("${OUTPUT_DIR}/${OUTPUT_PREFIX}.ibc", header=TRUE)

# Define the species codes and names
species_map <- data.frame(
  Code = c("pue", "uni", "ind", "nig", "gut", "abe", "tan", "aff", "chl", "gum", "ran", "atl", "cas", "eco", "gem", "flo", "pro", "may", "lib"),
  Name = c("puella", "unicolor", "indigo", "nigricans", "guttavarius", "aberrans", "Hypoplectrus sp. 1", "affinis", "chlorurus", "gummigutta", "randallorum", "atlahua", "castroaguirrei", "ecosur", "gemma", "floridae", "providencianus", "maya", "liberte")
)

# Extract species code from the Individual ID (IID)
ibc_data\$Species_Code <- str_extract(ibc_data\$IID, pattern = paste(species_map\$Code, collapse = "|"))

# Merge with species names
plot_data <- ibc_data %>%
  # Filter out individuals where species code is not found
  filter(!is.na(Species_Code)) %>%
  # Merge with the species map to get the full species names
  left_join(species_map, by = c("Species_Code" = "Code")) %>%
  rename(Species_Name = Name)

# Create the box and whisker plot for Fhat1 values by species
fhat1_plot <- ggplot(plot_data, aes(x = reorder(Species_Name, Fhat1, FUN = median), y = Fhat1, fill = Species_Name)) +
  geom_boxplot() +
  labs(
    title = "Inbreeding Coefficient (Fhat1) by Species",
    x = "Species",
    y = "Inbreeding Coefficient (Fhat1)"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
    legend.position = "none" # Remove the legend as species names are on the axis
  )

# Save the plot to a file
ggsave(filename = "${OUTPUT_DIR}/${OUTPUT_PREFIX}_Fhat1_by_species_boxplot.png", plot = fhat1_plot, width = 12, height = 8, dpi = 300)

cat("Box and whisker plot of Fhat1 by species saved to ${OUTPUT_DIR}/${OUTPUT_PREFIX}_Fhat1_by_species_boxplot.png\n")
EOF

echo "Plotting of IBC data completed."
