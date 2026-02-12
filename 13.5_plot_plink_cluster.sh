#!/bin/bash
#SBATCH --job-name=cluster_plots
#SBATCH --account=def-barrett
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/cluster_plots_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/cluster"
OUTPUT_PREFIX="phyps2_cluster"
R_LIBS_USER="/home/paiges/R/x86_64-pc-linux-gnu-library/4.2"
K_MIN="1"

# Load required modules
module load StdEnv/2023
module load r/4.4.0

# Check if clustering results exist
if [ ! -f "${OUTPUT_DIR}/max_k.txt" ]; then
    echo "ERROR: max_k.txt not found. Please run the clustering script first."
    exit 1
fi

# Read the maximum K value from the clustering step
max_k=$(cat "${OUTPUT_DIR}/max_k.txt")
echo "Reading clustering results for K values from $K_MIN to $max_k"

echo "Generating summary and plots..."
Rscript - <<EOF
# Set user library path
.libPaths(c("$R_LIBS_USER", .libPaths()))

# Load required libraries
library(ggplot2)
library(dplyr)
library(tidyr)
library(readr) 
library(purrr)

# Function to read cluster results
read_cluster_results <- function(k) {
    file_path <- sprintf("${OUTPUT_DIR}/${OUTPUT_PREFIX}_K%d.cluster2", k)
    cat(sprintf("\nReading cluster results for K = %d from: %s\n", k, file_path))

    if (file.exists(file_path)) {
        tryCatch({
            # Use read_delim with an explicit regex for multiple spaces
            data <- readr::read_delim(
                file_path,
                delim = "\\s+",
                col_names = c("FID", "IID", "SOL"),
                col_types = "cci", # Added a comma here
                trim_ws = TRUE,
                show_col_types = FALSE
            )      
            # Debugging step: print what R has read
            cat("--- Debugging: R has read the following data ---\n")
            print(head(data))
            cat("\n--- Debugging: R sees the following column types ---\n")
            print(sapply(data, class))
            cat("--------------------------------------------------\n\n")

            if (nrow(data) > 0) {
                cat(sprintf("Successfully read file. Dimensions: %d x %d\n", nrow(data), ncol(data)))
                cat(sprintf("SOL range: %d to %d\n", min(data$SOL), max(data$SOL)))
                data$K <- k
                return(data)
            } else {
                cat("File was read, but no valid data rows were found.\n")
                return(NULL)
            }
        }, error = function(e) {
            cat(sprintf("Error reading file %s: %s\n", file_path, e$message))
            return(NULL)
        })
    } else {
        cat(sprintf("File does not exist: %s\n", file_path))
        return(NULL)
    }
}

# Read results for all successful K values
cat("Reading cluster results for all K values...\n")
all_results <- purrr::map_dfr(${K_MIN}:${max_k}, function(k) {
    cat(sprintf("\n=== Processing K = %d ===\n", k))
    read_cluster_results(k)
})

# Check if we have any data
if (nrow(all_results) == 0) {
    cat("ERROR: No cluster results were successfully read!\n")
    quit(status = 1)
}

cat(sprintf("Combined data: %d rows, %d columns\n", nrow(all_results), ncol(all_results)))

# Calculate cluster proportions
cat("Calculating cluster proportions...\n")
cluster_proportions <- all_results %>%
    group_by(K, SOL) %>%
    summarise(count = n(), .groups = "drop") %>%
    group_by(K) %>%
    mutate(proportion = count / sum(count)) %>%
    ungroup()

# Plot cluster proportions
p1 <- ggplot(cluster_proportions, aes(x = factor(K), y = proportion, fill = factor(SOL))) +
    geom_bar(stat = "identity") +
    theme_minimal() +
    labs(title = "Cluster Proportions for Different K Values",
         x = "K (Number of Clusters)",
         y = "Proportion",
         fill = "Cluster") +
    scale_fill_brewer(palette = "Set1")

ggsave("${OUTPUT_DIR}/${OUTPUT_PREFIX}_cluster_proportions.png", p1, width = 12, height = 8, dpi = 300)
cat("Saved cluster proportions plot\n")

# Read and plot MDS results
mds_file <- "${OUTPUT_DIR}/${OUTPUT_PREFIX}_K${max_k}.mds"
cat(sprintf("Reading MDS file: %s\n", mds_file))

if (file.exists(mds_file)) {
    tryCatch({
        mds_results <- read.table(mds_file, header = TRUE, stringsAsFactors = FALSE)
        cat(sprintf("MDS data: %d rows, %d columns\n", nrow(mds_results), ncol(mds_results)))
        
        # Plot MDS results
        p2 <- ggplot(mds_results, aes(x = C1, y = C2, color = FID)) +
            geom_point(size = 3, alpha = 0.7) +
            theme_minimal() +
            labs(title = paste("MDS Plot of Genetic Distances (K =", ${max_k}, ")"),
                 x = "MDS Component 1",
                 y = "MDS Component 2",
                 color = "Family ID") +
            theme(legend.position = "none")  # Remove legend if too many families

        ggsave("${OUTPUT_DIR}/${OUTPUT_PREFIX}_mds_plot.png", p2, width = 10, height = 8, dpi = 300)
        cat("Saved MDS plot\n")
        
    }, error = function(e) {
        cat(sprintf("Error with MDS file: %s\n", e$message))
    })
} else {
    cat("MDS file not found\n")
}

# Create a cluster assignment summary plot
cluster_by_k <- all_results %>%
    group_by(K) %>%
    summarise(
        num_clusters = length(unique(SOL)),
        largest_cluster = max(table(SOL)),
        smallest_cluster = min(table(SOL)),
        .groups = "drop"
    )

p3 <- ggplot(cluster_by_k, aes(x = K)) +
    geom_line(aes(y = largest_cluster, color = "Largest cluster"), size = 1) +
    geom_line(aes(y = smallest_cluster, color = "Smallest cluster"), size = 1) +
    geom_point(aes(y = largest_cluster, color = "Largest cluster"), size = 3) +
    geom_point(aes(y = smallest_cluster, color = "Smallest cluster"), size = 3) +
    scale_x_continuous(breaks = ${K_MIN}:${max_k}) +
    labs(title = "Cluster Size Distribution Across K Values",
         x = "K (Number of Clusters)",
         y = "Number of Individuals",
         color = "Cluster Size") +
    scale_color_manual(values = c("Largest cluster" = "red", "Smallest cluster" = "blue"))

ggsave("${OUTPUT_DIR}/${OUTPUT_PREFIX}_cluster_sizes.png", p3, width = 10, height = 6, dpi = 300)
cat("Saved cluster sizes plot\n")

# Write summary statistics
summary_file <- "${OUTPUT_DIR}/${OUTPUT_PREFIX}_summary.txt"
sink(summary_file)
cat("=== PLINK Cluster Analysis Summary ===\n\n")
cat(sprintf("Analysis Date: %s\n", Sys.Date()))
cat(sprintf("Total individuals analyzed: %d\n", length(unique(all_results$FID))))
cat(sprintf("K values tested: %d to %d\n\n", ${K_MIN}, ${max_k}))

cat("Cluster distribution by K value:\n")
cat("================================\n")
for (k in ${K_MIN}:${max_k}) {
    cat(sprintf("\nK = %d:\n", k))
    k_results <- subset(all_results, K == k)
    cluster_table <- table(k_results$SOL)
    print(cluster_table)
    cat(sprintf("  Number of clusters: %d\n", length(cluster_table)))
    cat(sprintf("  Largest cluster: %d individuals\n", max(cluster_table)))
    cat(sprintf("  Smallest cluster: %d individuals\n", min(cluster_table)))
}

cat("\n\nCluster proportions summary:\n")
cat("============================\n")
print(cluster_proportions)

sink()

cat("Summary written to:", summary_file, "\n")
cat("\n=== Analysis Complete ===\n")
cat("Files generated:\n")
cat("- Cluster proportions plot: ${OUTPUT_PREFIX}_cluster_proportions.png\n")
cat("- MDS plot: ${OUTPUT_PREFIX}_mds_plot.png\n") 
cat("- Cluster sizes plot: ${OUTPUT_PREFIX}_cluster_sizes.png\n")
cat("- Summary statistics: ${OUTPUT_PREFIX}_summary.txt\n")
EOF
