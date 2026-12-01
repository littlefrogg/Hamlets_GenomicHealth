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

echo "Calculating summary statistics and FROH..."
Rscript - << EOF
# Set user library path
.libPaths(c("$R_LIBS_USER", .libPaths()))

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

# Create a histogram of FROH values
png("${OUTPUT_DIR}/${OUTPUT_PREFIX}_FROH_histogram.png", width=800, height=600)
hist(summary_stats\$FROH, main="Distribution of FROH", xlab="FROH", col="skyblue", border="black")
dev.off()

cat("FROH histogram saved to ${OUTPUT_DIR}/${OUTPUT_PREFIX}_FROH_histogram.png\n")
EOF

echo "ROH analysis, summary statistics calculation, FROH calculation, and plotting completed."
