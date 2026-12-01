#!/bin/bash
#SBATCH --job-name=vcftools_tajima_d_species
#SBATCH --account=def-barrett
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/vcftools_tajima_d_species_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# -----------------------------------------------------------------------------
# Script to calculate and plot Tajima's D per species from a whole-genome VCF.
# This script first loops through each species to calculate Tajima's D
# individually, then uses R to combine the results and create plots.
# -----------------------------------------------------------------------------

# Declare variables
INPUT_VCF="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/phyps2e_all_maf_filtered.vcf.gz"
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/vcftools_phyps2e"
WINDOW_SIZE="50000"  # 50kb window size

# Load required modules
module load vcftools/0.1.16

# Create output directory
mkdir -p "$OUTPUT_DIR"

# -----------------------------------------------------------------------------
# Part 1: Prepare the sample list and calculate Tajima's D for each species.
# -----------------------------------------------------------------------------

echo "Creating sample list file from VCF header..."
# This command extracts the sample IDs from the VCF header and writes them to a file.
# It finds the line starting with #CHROM, selects columns from the 10th one to the end,
# and replaces tabs with newlines to put each sample ID on a new line.
grep "#CHROM" "$INPUT_VCF" | cut -f10- | tr '\t' '\n' > "/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/species_codes_list.txt"

echo "Calculating Tajima's D for each species..."

# Array of species codes from the species_map
species_codes=("pue" "uni" "ind" "nig" "gut" "abe" "tan" "aff" "chl" "gum" "ran" "atl" "cas" "eco" "gem" "flo" "pro" "may" "lib")

# Loop through each species code
for sp_code in "${species_codes[@]}"
do
  echo "Processing species: $sp_code..."

  # Create a temporary file with the sample IDs for the current species.
  # This assumes your sample names contain the species code (e.g., 13310puequi).
  # You might need to adjust the 'grep' command based on your exact naming convention.
  # For example, if your IDs are `SampleName_pue_123`, you would use `grep "_${sp_code}_"`.
  # A simple `grep` should work for your example `13310puequi`.
  grep "$sp_code" /home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/species_codes_list.txt > "${OUTPUT_DIR}/${sp_code}.keep"

  # Check if the .keep file is empty. If it is, skip this species.
  if [ ! -s "${OUTPUT_DIR}/${sp_code}.keep" ]; then
    echo "Warning: No samples found for species $sp_code. Skipping..."
    continue
  fi

  # Run vcftools for the specific species, using the --keep flag
  vcftools --gzvcf "$INPUT_VCF" \
           --TajimaD "$WINDOW_SIZE" \
           --keep "${OUTPUT_DIR}/${sp_code}.keep" \
           --out "${OUTPUT_DIR}/${sp_code}_tajima_d"
done

echo "Individual Tajima's D calculations completed."

# -----------------------------------------------------------------------------
# Part 2: Use R to combine the results and create plots.
# -----------------------------------------------------------------------------

# Load required R modules
module load StdEnv/2023
module load r/4.4.0

echo "Combining results and creating plots with R..."
Rscript - << EOF
# Set user library path
.libPaths(c("$R_LIBS_USER", .libPaths()))

# Load required libraries
library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(paletteer) # New library for color palettes

# Set the output directory from the bash script
OUTPUT_DIR <- "${OUTPUT_DIR}"

# -----------------------------------------------------------------------------
# Data processing
# -----------------------------------------------------------------------------

# Read the species map provided by the user
species_map <- data.frame(
  species_code = c("pue", "uni", "ind", "nig", "gut", "abe", "tan", "aff", "chl", "gum", "ran", "atl", "cas", "eco", "gem", "flo", "pro", "may", "lib"),
  species_name = c("puella", "unicolor", "indigo", "nigricans", "guttavarius", "aberrans", "Hypoplectrus sp. 1", "affinis", "chlorurus", "gummigutta", "randallorum", "atlahua", "castroaguirrei", "ecosur", "gemma", "floridae", "providencianus", "maya", "liberte")
)

# Find all the .Tajima.D files generated in the loop
file_list <- list.files(path=OUTPUT_DIR, pattern="tajima_d.Tajima.D$", full.names=TRUE)

# Read and combine all files into one data frame
combined_data <- data.frame()
for (file_path in file_list) {
  # Extract the species code from the filename
  file_name <- basename(file_path)
  species_code <- str_extract(file_name, "^[a-z]{3}") # Extract the first 3 letters

  # Read the data for the current species
  species_data <- read.table(file_path, header=TRUE)

  # Add a 'species_code' column
  species_data\$species_code <- species_code

  # Filter out NA values which can occur in windows with no data
  species_data_clean <- na.omit(species_data)

  # Combine with the main data frame
  combined_data <- bind_rows(combined_data, species_data_clean)
}

# Merge with the species map to get the full species names
final_data <- left_join(combined_data, species_map, by="species_code")

# -----------------------------------------------------------------------------
# Plotting
# -----------------------------------------------------------------------------

# Create the box and whisker plot of Tajima's D by species
p_boxplot <- ggplot(final_data, aes(x=species_name, y=TajimaD, fill=species_name)) +
  geom_boxplot() +
  geom_hline(yintercept=0, linetype="dashed", color="red") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title="Tajima's D Distribution by Species",
       x="Species",
       y="Tajima's D") +
  scale_fill_paletteer_d("ggthemes::Tableau_20") +
  theme(legend.position = "right")

# Save the box and whisker plot
ggsave(file.path(OUTPUT_DIR, "tajima_d_boxplot_by_species.png"), plot=p_boxplot, width=15, height=8, dpi=300)

cat("Box and whisker plot of Tajima's D by species has been saved.\n")
EOF

echo "All analysis and plotting completed."
