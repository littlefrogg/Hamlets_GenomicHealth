#!/bin/bash
#SBATCH --job-name=plink_roh
#SBATCH --account=def-barrett
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/plink_roh_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
INPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/ld_pruned"
INPUT_PREFIX="phyps2e_ld_pruned"
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/roh"
OUTPUT_PREFIX="phyps2e_roh"
R_LIBS_USER="$HOME/R/library"  # Set a user-specific R library location
NTHREADS="1"

# ROH parameters
MIN_SNP="50"        # Minimum number of SNPs in a ROH
MIN_KB="100"        # Minimum length of a ROH in kb
MAX_GAP="1000"      # Maximum gap between SNPs in kb
MAX_HETS="1"        # Maximum number of heterozygous SNPs allowed in a ROH
WINDOW_SNP="50"     # Number of SNPs to scan as a sliding window
WINDOW_HET="1"      # Maximum number of heterozygous SNPs in a window
WINDOW_MISS="5"     # Maximum number of missing calls in a window

# Load required modules
module load StdEnv/2020
module load plink/1.9b_6.21-x86_64


# Create output directory
mkdir -p "$OUTPUT_DIR"

# Change to the input directory
cd "$INPUT_DIR"

# Perform ROH analysis
echo "Performing ROH analysis..."
plink --bfile "$INPUT_PREFIX" \
      --homozyg \
      --homozyg-snp "$MIN_SNP" \
      --homozyg-kb "$MIN_KB" \
      --homozyg-gap "$MAX_GAP" \
      --homozyg-density 50 \
      --homozyg-window-snp "$WINDOW_SNP" \
      --homozyg-window-het "$WINDOW_HET" \
      --homozyg-window-missing "$WINDOW_MISS" \
      --homozyg-window-threshold 0.05 \
      --out "${OUTPUT_DIR}/${OUTPUT_PREFIX}" \
      --allow-extra-chr \
      --threads "$NTHREADS"

echo "ROH analysis completed. Results are saved in $OUTPUT_DIR"

# Calculate summary statistics and FROH
module load StdEnv/2023
module load r/4.4.0

echo "Calculating summary statistics, FROH, and creating species plots..."
Rscript - << EOF
# Ensure necessary R packages are installed and loaded
# If you get an error, uncomment and run the following line in an interactive R session:
# install.packages(c("ggplot2", "stringr", "paletteer", "ggthemes"), repos="https://cran.r-project.org")
.libPaths(c("$R_LIBS_USER", .libPaths()))
library(ggplot2)
library(stringr)
library(paletteer)
library(ggthemes)

# Read the ROH output
roh_data <- read.table("${OUTPUT_DIR}/${OUTPUT_PREFIX}.hom", header=TRUE)

# Read the .fam file to get the total number of individuals
fam_data <- read.table("${INPUT_DIR}/${INPUT_PREFIX}.fam", header=FALSE)

# Calculate the total genome length
bim_data <- read.table("${INPUT_DIR}/${INPUT_PREFIX}.bim", header=FALSE)
total_genome_length <- sum(as.numeric(bim_data\$V4))

# Calculate summary statistics
total_roh_length <- tapply(roh_data\$KB, roh_data\$IID, sum)
mean_roh_length <- tapply(roh_data\$KB, roh_data\$IID, mean)
num_roh <- table(roh_data\$IID)

# Calculate FROH
froh <- total_roh_length / (total_genome_length / 1000)  # Convert genome length to Kb

# Combine statistics
summary_stats <- data.frame(
  IID = names(total_roh_length),
  Total_ROH_Length_KB = total_roh_length,
  Mean_ROH_Length_KB = mean_roh_length,
  Number_of_ROH = as.vector(num_roh),
  FROH = froh
)

# Add individuals with no ROH (FROH = 0)
all_individuals <- fam_data\$V2
missing_individuals <- setdiff(all_individuals, summary_stats\$IID)
if (length(missing_individuals) > 0) {
  missing_stats <- data.frame(
    IID = missing_individuals,
    Total_ROH_Length_KB = 0,
    Mean_ROH_Length_KB = 0,
    Number_of_ROH = 0,
    FROH = 0
  )
  summary_stats <- rbind(summary_stats, missing_stats)
}

# Sort the dataframe by IID
summary_stats <- summary_stats[order(summary_stats\$IID),]

# Write summary statistics to file
write.table(summary_stats, file="${OUTPUT_DIR}/${OUTPUT_PREFIX}_summary_with_FROH.txt",
            row.names=FALSE, quote=FALSE, sep="\t")

cat("Summary statistics and FROH calculated and saved to ${OUTPUT_DIR}/${OUTPUT_PREFIX}_summary_with_FROH.txt\n")

# --- SPECIES PLOTTING ---

# Define the species codes and names from your list
species_map <- data.frame(
  Code = c("pue", "uni", "ind", "nig", "gut", "abe", "tan", "aff", "chl", "gum", "ran", "atl", "cas", "eco", "gem", "flo", "pro", "may", "lib"),
  Name = c("puella", "unicolor", "indigo", "nigricans", "guttavarius", "aberrans", "Hypoplectrus sp. 1", "affinis", "chlorurus", "gummigutta", "randallorum", "atlahua", "castroaguirrei", "ecosur", "gemma", "floridae", "providencianus", "maya", "liberte")
)

# Use regular expressions to extract the 3-letter species code
# A more robust regex is needed as the code is not always at the same position
pattern <- paste(species_map\$Code, collapse = "|")
summary_stats\$Species_Code <- str_extract(summary_stats\$IID, pattern)

# Merge the summary data with the species mapping to get full names
plot_data <- merge(summary_stats, species_map, by.x = "Species_Code", by.y = "Code", all.x = TRUE)

# Handle individuals with no species code found (if any)
plot_data\$Name[is.na(plot_data\$Name)] <- "Unknown"

# Create the box and whisker plot
species_plot <- ggplot(plot_data, aes(x = reorder(Name, FROH, FUN = median), y = FROH, fill = Name)) +
  geom_boxplot() +
  labs(
    title = "FROH Distribution by Species",
    x = "Species",
    y = "FROH (Fraction of Genome in ROH)"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.position = "none" # Remove the legend as species names are on the axis
  )

# Save the plot to a file
ggsave(filename = "${OUTPUT_DIR}/${OUTPUT_PREFIX}_FROH_by_species_boxplot.png", plot = species_plot, width = 12, height = 8, dpi = 300)

cat("Box and whisker plot saved to ${OUTPUT_DIR}/${OUTPUT_PREFIX}_FROH_by_species_boxplot.png\n")

# --- CODE FOR ROH LENGTH vs NUMBER PLOTTING ---

# Create the scatter plot of total ROH length vs. number of ROH
# Use the 'plot_data' dataframe which already contains species information
roh_length_vs_count_plot <- ggplot(plot_data, aes(x = Total_ROH_Length_KB, y = Number_of_ROH, color = Name)) +
  geom_point(alpha = 0.6) +
  labs(
    title = "Total ROH Length vs. Number of ROH",
    x = "Total ROH Length (kb)",
    y = "Number of ROH",
    color = "Species" # Label for the color legend
  ) +
  theme_minimal() +
  scale_color_paletteer_d("ggthemes::Tableau_20") +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "right")

# Save the plot to a file
ggsave(filename = "${OUTPUT_DIR}/${OUTPUT_PREFIX}_ROH_length_vs_count_scatterplot.png", plot = roh_length_vs_count_plot, width = 10, height = 6, dpi = 300)

cat("Colour-coded scatter plot of ROH length vs. number of ROH saved to ${OUTPUT_DIR}/${OUTPUT_PREFIX}_ROH_length_vs_count_scatterplot.png\n")

# --- STACKED BAR PLOT: ROH COVERAGE BY LENGTH BIN ---

# Bin ROH by length (in kb)
roh_data$ROH_bin <- cut(
  roh_data$KB,
  breaks = c(-Inf, 2000, 5000, Inf),
  labels = c("Small (<2Mb)", "Medium (2-5Mb)", "Long (>5Mb)")
)

# Calculate total genome length in kb
# (already loaded as bim_data above)
total_genome_length_kb <- sum(as.numeric(bim_data$V4)) / 1000

# For each individual and ROH bin, sum ROH length
library(dplyr)
roh_coverage <- roh_data %>%
  group_by(IID, ROH_bin) %>%
  summarise(ROH_length_kb = sum(KB), .groups = 'drop')

# Calculate % genome covered by each ROH bin
roh_coverage <- roh_coverage %>%
  mutate(Percent_Genome = 100 * ROH_length_kb / total_genome_length_kb)

# Add species info
roh_coverage$Species_Code <- str_extract(roh_coverage$IID, pattern)
roh_coverage <- merge(roh_coverage, species_map, by.x = "Species_Code", by.y = "Code", all.x = TRUE)
roh_coverage$Name[is.na(roh_coverage$Name)] <- "Unknown"

# Order individuals by species for plotting
roh_coverage$IID <- factor(roh_coverage$IID, levels = unique(roh_coverage$IID[order(roh_coverage$Name)]))

# Plot
bar_colors <- c("Long (>5Mb)" = "#b3cde3", "Medium (2-5Mb)" = "#6497b1", "Small (<2Mb)" = "#005b96")
stacked_bar <- ggplot(roh_coverage, aes(x = IID, y = Percent_Genome, fill = ROH_bin)) +
  geom_bar(stat = "identity") +
  facet_grid(. ~ Name, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = bar_colors, name = "ROH Length") +
  labs(
    title = "Stacked Barplot: ROH Genome Coverage by Length Bin",
    x = "Individual (grouped by species)",
    y = "% Genome in ROH"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, size = 6),
    panel.spacing = unit(0.2, "lines"),
    strip.text.x = element_text(size = 8)
  )

ggsave(filename = paste0("${OUTPUT_DIR}/${OUTPUT_PREFIX}_ROH_coverage_stacked_barplot.png"), plot = stacked_bar, width = 16, height = 6, dpi = 300)
cat("Stacked barplot of ROH genome coverage by length bin saved to ${OUTPUT_DIR}/${OUTPUT_PREFIX}_ROH_coverage_stacked_barplot.png\n")
EOF

echo "ROH analysis, summary statistics calculation, and plotting completed."
