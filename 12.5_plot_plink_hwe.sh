#!/bin/bash
#SBATCH --job-name=hwe_viz
#SBATCH --account=def-barrett
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/hwe_viz_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Exit immediately if a command exits with a non-zero status
set -e

# Declare variables
INPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/hwe"
BIM_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data"
INPUT_PREFIX="phyps2e_hwe"
BIM_PREFIX="phyps2e_all_maf_filtered"
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/hwe"
R_LIBS_USER="$HOME/R/library"

# Load required modules
module load StdEnv/2020
module load r/4.1.2

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Check if the input file exists
if [ ! -f "${INPUT_DIR}/${INPUT_PREFIX}.hwe" ]; then
    echo "Error: Hardy-Weinberg test file not found at ${INPUT_DIR}/${INPUT_PREFIX}.hwe"
    exit 1
fi

# Check if the BIM file exists (needed for SNP positions)
if [ ! -f "${BIM_DIR}/${BIM_PREFIX}.bim" ]; then
    echo "Error: BIM file not found at ${BIM_DIR}/${BIM_PREFIX}.bim"
    exit 1
fi

# Run the R script for visualization
echo "Running R script to generate visualization plots..."

R --vanilla << EOF

# Set the user R library path
.libPaths("$R_LIBS_USER")

# Check if necessary packages are present
list.of.packages <- c("qqman", "dplyr")
new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[,"Package"])]
if(length(new.packages)) {
    message("The following packages are not found in your R library: ", paste(new.packages, collapse=", "))
    message("Please install them by running this command on the command line:")
    message("R --vanilla -e 'install.packages(c(\"qqman\", \"dplyr\"), lib=\"$R_LIBS_USER\", repos=\"https://cloud.r-project.org/\")'")
    # Stop execution if packages are missing
    stop("Required packages are not installed. Exiting script.")
}

# Load the packages
library(qqman)
library(dplyr)

# Define file paths
input_file <- "${INPUT_DIR}/${INPUT_PREFIX}.hwe"
bim_file <- "${BIM_DIR}/${BIM_PREFIX}.bim"
output_prefix <- "${OUTPUT_DIR}/${INPUT_PREFIX}"

# Read the PLINK HWE results file.
# The `HW` file has columns for CHR, SNP, TEST, O(HOM), E(HOM), P, and GENO.
hwe_data <- read.table(input_file, header = TRUE, stringsAsFactors = FALSE)

# Read the PLINK BIM file to get the SNP base pair (BP) positions.
# The BIM file has 6 columns, we are interested in columns 1 (CHR), 2 (SNP), and 4 (BP).
bim_data <- read.table(bim_file, header = FALSE, stringsAsFactors = FALSE, col.names = c("CHR", "SNP", "cM", "BP", "A1", "A2"))

# Merge the HWE data with the BIM data to get the BP information for plotting
plot_data <- left_join(hwe_data, bim_data, by = "SNP", suffix = c(".hwe", ".bim"))

# Ensure the columns for plotting are of the correct type and rename them
plot_data\$P <- as.numeric(as.character(plot_data\$P.hwe))
plot_data\$CHR <- as.numeric(as.character(plot_data\$CHR.hwe))
plot_data\$BP <- as.numeric(as.character(plot_data\$BP))

# Drop rows with missing values that might have resulted from the merge
plot_data <- na.omit(plot_data)

# Create the Manhattan plot and save it to a PDF file
pdf(paste0(output_prefix, "_manhattan_plot.pdf"), width = 10, height = 7)
manhattan(plot_data,
          main = "Hardy-Weinberg Equilibrium Test Results (Manhattan Plot)",
          p = "P",
          snp = "SNP",
          chr = "CHR",
          bp = "BP",
          suggestiveline = FALSE,
          genomewideline = -log10(0.00001), # Add a line for your specified p-value threshold
          annotatePval = 0.000001, # Annotate significant SNPs below a certain p-value
          annotateTop = TRUE,
          col = c("blue4", "orange3"))
dev.off()

# Create the Q-Q plot and save it to a PDF file
pdf(paste0(output_prefix, "_qq_plot.pdf"), width = 7, height = 7)
qq(plot_data\$P, main = "Hardy-Weinberg Equilibrium Q-Q Plot", las=1)
dev.off()

print("R script completed. Plots saved as PDF files.")

EOF

echo "Visualization script completed. Check the output directory for the plots."
