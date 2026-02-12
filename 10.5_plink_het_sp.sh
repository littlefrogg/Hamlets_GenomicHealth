#!/bin/bash
#SBATCH --job-name=plink_het_species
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
# Ensure necessary R packages are installed and loaded
# If you get an error, uncomment and run the following line in an interactive R session:
# install.packages(c("ggplot2", "stringr"), repos="https://cran.r-project.org")
.libPaths(c("$R_LIBS_USER", .libPaths()))
library(ggplot2)
library(stringr)

# Read the heterozygosity output
het_data <- read.table("${OUTPUT_DIR}/${OUTPUT_PREFIX}.het", header=TRUE)

# Calculate F coefficient (inbreeding coefficient)
# The calculation is based on the formula: F = (O.HOM. - E.HOM.) / (N.NM. - E.HOM.)
het_data\$F <- (het_data\$O.HOM. - het_data\$E.HOM.) / (het_data\$N.NM. - het_data\$E.HOM.)

# Write summary statistics to file
summary_stats <- summary(het_data\$F)
sd_F <- sd(het_data\$F)
sink("${OUTPUT_DIR}/${OUTPUT_PREFIX}_summary.txt")
cat("Summary Statistics for F (Inbreeding Coefficient):\n")
print(summary_stats)
cat("\nStandard Deviation of F:", sd_F, "\n")
sink()
cat("Summary statistics saved to ${OUTPUT_DIR}/${OUTPUT_PREFIX}_summary.txt\n")

# --- NEW CODE FOR SPECIES PLOTTING ---

# Define the species codes and names
species_map <- data.frame(
  Code = c("pue", "uni", "ind", "nig", "gut", "abe", "tan", "aff", "chl", "gum", "ran", "atl", "cas", "eco", "gem", "flo", "pro", "may", "lib"),
  Name = c("puella", "unicolor", "indigo", "nigricans", "guttavarius", "aberrans", "Hypoplectrus sp. 1", "affinis", "chlorurus", "gummigutta", "randallorum", "atlahua", "castroaguirrei", "ecosur", "gemma", "floridae", "providencianus", "maya", "liberte")
)

# Use regular expressions to extract the 3-letter species code
pattern <- paste(species_map\$Code, collapse = "|")
het_data\$Species_Code <- str_extract(het_data\$IID, pattern)

# Merge the data with the species mapping to get full names
plot_data <- merge(het_data, species_map, by.x = "Species_Code", by.y = "Code", all.x = TRUE)

# Handle individuals with no species code found (if any)
plot_data\$Name[is.na(plot_data\$Name)] <- "Unknown"

# Create the box and whisker plot
species_plot <- ggplot(plot_data, aes(x = reorder(Name, F, FUN = median), y = F, fill = Name)) +
  geom_boxplot() +
  labs(
    title = "Inbreeding Coefficient (F) by Species",
    x = "Species",
    y = "Inbreeding Coefficient (F)"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.position = "none" # Remove the legend as species names are on the axis
  )

# Save the plot to a file
ggsave(filename = "${OUTPUT_DIR}/${OUTPUT_PREFIX}_F_by_species_boxplot.png", plot = species_plot, width = 12, height = 8, dpi = 300)

cat("Box and whisker plot saved to ${OUTPUT_DIR}/${OUTPUT_PREFIX}_F_by_species_boxplot.png\n")
EOF

echo "Heterozygosity analysis, summary statistics calculation, and plotting completed."
