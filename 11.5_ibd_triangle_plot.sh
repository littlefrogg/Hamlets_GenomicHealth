#!/bin/bash
#SBATCH --job-name=ibd_triangle_plot
#SBATCH --account=def-barrett
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/ibd_triangle_plot_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/ibd"
OUTPUT_PREFIX="phyps2e_ibd"
R_LIBS_USER="$HOME/R/library"  # Set a user-specific R library location

# Load required modules
module load StdEnv/2023
module load r/4.4.0

echo "Creating IBD triangle heatmap..."

Rscript - << EOF
# Load necessary libraries
# If you don't have these, install them using install.packages()
.libPaths(c("$R_LIBS_USER", .libPaths()))
library(readr)
library(dplyr)
library(stringr)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(cowplot)

# -----------------------------------------------------------------------------
## 1. Data Preparation
# -----------------------------------------------------------------------------

# Define the paths and filenames
ibd_file <- file.path("${OUTPUT_DIR}", paste0("${OUTPUT_PREFIX}", ".genome"))
output_file <- file.path("${OUTPUT_DIR}", "ibd_triangle_heatmap.pdf")

# Define the species codes and names
species_map <- data.frame(
  Code = c("pue", "uni", "ind", "nig", "gut", "abe", "tan", "aff", "chl", "gum", "ran", "atl", "cas", "eco", "gem", "flo", "pro", "may", "lib"),
  Name = c("puella", "unicolor", "indigo", "nigricans", "guttavarius", "aberrans", "Hypoplectrus sp. 1", "affinis", "chlorurus", "gummigutta", "randallorum", "atlahua", "castroaguirrei", "ecosur", "gemma", "floridae", "providencianus", "maya", "liberte")
)

# Read the IBD data
ibd_data <- read.table(ibd_file, header = TRUE) %>%
  rename(ID1 = IID1, ID2 = IID2) %>%
  select(ID1, ID2, PI_HAT) %>%
  mutate(
    # Extract the first three lowercase letters after the numbers as species code
    Species1_Code = str_extract(ID1, "[a-z]{3}"),
    Species2_Code = str_extract(ID2, "[a-z]{3}")
  ) %>%
  filter(!is.na(Species1_Code) & !is.na(Species2_Code)) %>%
  left_join(species_map, by = c("Species1_Code" = "Code")) %>%
  rename(spec = Name) %>%
  left_join(species_map, by = c("Species2_Code" = "Code")) %>%
  rename(spec2 = Name)

# Print to check extraction worked
print(head(ibd_data[, c("ID1", "Species1_Code", "ID2", "Species2_Code", "spec", "spec2")]))

# NEW: The most robust way to get a unique, sorted list of all IDs.
all_unique_ids <- sort(unique(c(as.character(ibd_data$ID1), as.character(ibd_data$ID2))))

# Create the data frame for species labels. This needs to be based on
# a guaranteed-unique list of IDs.
id_labs <- tibble(
  ID = all_unique_ids,
  Species_Code = str_extract(ID, "[a-z]{3}")
) %>%
  left_join(species_map, by = c("Species_Code" = "Code")) %>%
  rename(spec = Name) %>%
  select(ID, spec)

# Prepare the data for plotting
relscores <- ibd_data %>%
  mutate(
    ID1 = factor(ID1, levels = all_unique_ids),
    ID2 = factor(ID2, levels = all_unique_ids),
    x_prep = as.numeric(ID1),
    y_prep = as.numeric(ID2),
    x = ifelse(x_prep < y_prep, x_prep, y_prep),
    y = ifelse(x_prep < y_prep, y_prep, x_prep)
  )

# Recalculate the species boxes based on the new, unique ID list
spec_box <- id_labs %>%
  group_by(spec) %>%
  count() %>%
  ungroup() %>%
  mutate(
    start = cumsum(lag(x = n, default = 0)) + 0.6,
    end = start + n - 0.2
  )

# Define custom colors (you can adjust these)
maycols <- c("#FFC20A", "#0C7BDC", "#E89B1D", "#E69F00", "#56B4E9")
clr <- unname(maycols[c(4, 5, 1, 3, 2)])

# -----------------------------------------------------------------------------
## 2. Plotting
# -----------------------------------------------------------------------------

p_ibd <- ggplot() +
  coord_equal() +
  geom_tile(data = relscores, aes(x = x, y = y, fill = PI_HAT)) +
  geom_segment(data = spec_box, aes(x = start, xend = end, y = -0.7, yend = -0.7, col = spec), linewidth = 1) +
  geom_segment(data = spec_box, aes(x = end, xend = end, y = -0.7 - 0.4, xend = -0.7 + 0.4, col = spec), linewidth = 1) +
  geom_segment(data = spec_box, aes(x = start, xend = start, y = -0.7 - 0.4, yend = -0.7 + 0.4, col = spec), linewidth = 1) +
  ggrepel::geom_label_repel(data = spec_box, aes(x = (start + end) / 2, y = -0.7, label = spec, col = spec), nudge_y = 0, force = 0) +
  geom_segment(data = spec_box, aes(y = start, yend = end, x = -0.7, xend = -0.7, col = spec), linewidth = 1) +
  geom_segment(data = spec_box, aes(y = end, yend = end, x = -0.7 - 0.4, xend = -0.7 + 0.4, col = spec), linewidth = 1) +
  geom_segment(data = spec_box, aes(y = start, yend = start, x = -0.7 - 0.4, xend = -0.7 + 0.4, col = spec), linewidth = 1) +
  scale_fill_distiller(name = 'PI_HAT', type = 'seq', palette = 'Blues', direction = 1) +
  scale_color_manual(values = clr, guide = FALSE) +
  scale_x_continuous(breaks = 1:length(all_unique_ids), labels = all_unique_ids, expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:length(all_unique_ids), labels = all_unique_ids, expand = c(0.022, 0)) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = -90, hjust = 0),
    panel.grid = element_blank(),
    axis.title = element_blank()
  )

# Save the plot
ggsave(output_file, p_ibd, device = 'pdf', width = 169, height = 169, units = 'mm')

cat("IBD triangle heatmap saved to", output_file, "\n")
EOF

echo "Plotting of IBD data completed."
