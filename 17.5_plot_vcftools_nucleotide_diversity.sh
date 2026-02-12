#!/bin/bash
#SBATCH --job-name=plot_nuc_div_R
#SBATCH --account=def-barrett
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/plot_nuc_div_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Declare variables
INPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/vcftools_phyps2e"
OUTPUT_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/vcftools_phyps2e"
SITES_PI_FILE="${INPUT_DIR}/phyps2e_nucleotide_diversity.sites.pi"
WINDOWED_PI_FILE="${INPUT_DIR}/phyps2e_nucleotide_diversity_sliding.windowed.pi"

# Load required modules
module load StdEnv/2023
module load r/4.4.0

# Create the R plotting script
cat > plot_nucleotide_diversity.R << 'EOF'
#!/usr/bin/env Rscript

# Load required packages (install if needed)
required_packages <- c("ggplot2", "dplyr", "readr")

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    message(paste("Installing", pkg, "..."))
    install.packages(pkg, repos = "https://cran.rstudio.com/", dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}

# Simple rolling mean function to replace zoo::rollmean
rolling_mean <- function(x, k) {
  n <- length(x)
  result <- rep(NA, n)
  half_window <- floor(k/2)
  
  for (i in (half_window + 1):(n - half_window)) {
    result[i] <- mean(x[(i - half_window):(i + half_window)], na.rm = TRUE)
  }
  return(result)
}

# Get command line arguments
args <- commandArgs(trailingOnly = TRUE)
sites_file <- args[1]
windowed_file <- args[2]
output_dir <- args[3]

# Function to plot per-site nucleotide diversity
plot_site_pi <- function(sites_file, output_dir) {
  cat("Reading sites pi data from", sites_file, "\n")
  
  # Check if file exists
  if (!file.exists(sites_file)) {
    cat("Warning: Sites pi file not found:", sites_file, "\n")
    return()
  }
  
  # Read the sites pi file
  df <- read_delim(sites_file, delim = "\t", show_col_types = FALSE)
  cat("Loaded", nrow(df), "sites\n")
  cat("Columns:", paste(colnames(df), collapse = ", "), "\n")
  
  # Create plots
  p1 <- ggplot(df, aes(x = PI)) +
    geom_histogram(bins = 50, alpha = 0.7, fill = "steelblue", color = "black") +
    labs(title = "Distribution of Per-Site π",
         x = "Nucleotide Diversity (π)",
         y = "Frequency") +
    theme_minimal()
  
  # Pi by chromosome (if CHROM column exists)
  if ("CHROM" %in% colnames(df)) {
    chrom_pi <- df %>%
      group_by(CHROM) %>%
      summarise(mean_pi = mean(PI, na.rm = TRUE), .groups = 'drop') %>%
      arrange(desc(mean_pi))
    
    p2 <- ggplot(chrom_pi, aes(x = reorder(CHROM, -mean_pi), y = mean_pi)) +
      geom_bar(stat = "identity", fill = "coral", alpha = 0.7) +
      labs(title = "Mean π by Chromosome",
           x = "Chromosome",
           y = "Mean π") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  } else {
    p2 <- ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = "No chromosome info available") +
      labs(title = "Mean π by Chromosome") +
      theme_void()
  }
  
  # Cumulative distribution
  df_sorted <- df %>%
    arrange(PI) %>%
    mutate(cumulative = row_number() / n())
  
  p3 <- ggplot(df_sorted, aes(x = PI, y = cumulative)) +
    geom_line(color = "darkgreen", size = 1) +
    labs(title = "Cumulative Distribution of π",
         x = "Nucleotide Diversity (π)",
         y = "Cumulative Probability") +
    theme_minimal()
  
  # Summary statistics plot
  stats_summary <- data.frame(
    Statistic = c("Mean π", "Median π", "Std π", "Min π", "Max π", 
                  "Sites with π > 0", "Total sites"),
    Value = c(sprintf("%.6f", mean(df$PI, na.rm = TRUE)),
              sprintf("%.6f", median(df$PI, na.rm = TRUE)),
              sprintf("%.6f", sd(df$PI, na.rm = TRUE)),
              sprintf("%.6f", min(df$PI, na.rm = TRUE)),
              sprintf("%.6f", max(df$PI, na.rm = TRUE)),
              sum(df$PI > 0, na.rm = TRUE),
              nrow(df))
  )
  
  p4 <- ggplot(stats_summary, aes(x = 1, y = seq_along(Statistic))) +
    geom_text(aes(label = paste(Statistic, ":", Value)), hjust = 0, size = 3) +
    xlim(0.5, 2) +
    ylim(0.5, nrow(stats_summary) + 0.5) +
    labs(title = "Summary Statistics") +
    theme_void()
  
  # Save plots
  output_file_png1 <- file.path(output_dir, "per_site_pi_distribution.png")
  output_file_png2 <- file.path(output_dir, "per_site_pi_by_chrom.png")
  output_file_png3 <- file.path(output_dir, "per_site_pi_cumulative.png")
  output_file_png4 <- file.path(output_dir, "per_site_pi_stats.png")
  
  ggsave(output_file_png1, p1, width = 8, height = 6, dpi = 300)
  ggsave(output_file_png2, p2, width = 8, height = 6, dpi = 300)
  ggsave(output_file_png3, p3, width = 8, height = 6, dpi = 300)
  ggsave(output_file_png4, p4, width = 8, height = 6, dpi = 300)
  
  cat("Site pi plots saved to", dirname(output_file_png1), "\n")
}

# Function to plot windowed nucleotide diversity
plot_windowed_pi <- function(windowed_file, output_dir) {
  cat("Reading windowed pi data from", windowed_file, "\n")
  
  # Check if file exists
  if (!file.exists(windowed_file)) {
    cat("Warning: Windowed pi file not found:", windowed_file, "\n")
    return()
  }
  
  # Read the windowed pi file
  df <- read_delim(windowed_file, delim = "\t", show_col_types = FALSE)
  cat("Loaded", nrow(df), "windows\n")
  cat("Columns:", paste(colnames(df), collapse = ", "), "\n")
  
  # Manhattan plot (if multiple chromosomes)
  if ("CHROM" %in% colnames(df) && length(unique(df$CHROM)) > 1) {
    # Create position offset for each chromosome
    chrom_lengths <- df %>%
      group_by(CHROM) %>%
      summarise(max_pos = max(BIN_START), .groups = 'drop') %>%
      arrange(CHROM) %>%
      mutate(offset = cumsum(c(0, head(max_pos, -1))))
    
    df <- df %>%
      left_join(chrom_lengths, by = "CHROM") %>%
      mutate(plot_pos = offset + BIN_START)
    
    p1 <- ggplot(df, aes(x = plot_pos, y = PI, color = as.factor(CHROM))) +
      geom_point(alpha = 0.6, size = 0.5) +
      labs(title = "Genome-wide Nucleotide Diversity",
           x = "Genomic Position",
           y = "π",
           color = "Chromosome") +
      theme_minimal() +
      theme(legend.position = "bottom")
    
    # Only show legend if not too many chromosomes
    if (length(unique(df$CHROM)) > 20) {
      p1 <- p1 + theme(legend.position = "none")
    }
  } else {
    # Single chromosome or no chromosome info
    p1 <- ggplot(df, aes(x = BIN_START, y = PI)) +
      geom_line(alpha = 0.7, size = 0.5, color = "steelblue") +
      labs(title = "Nucleotide Diversity Along Genome",
           x = "Position",
           y = "π") +
      theme_minimal()
  }
  
  # Distribution of windowed pi values
  p2 <- ggplot(df, aes(x = PI)) +
    geom_histogram(bins = 50, alpha = 0.7, fill = "coral", color = "black") +
    labs(title = "Distribution of Windowed π Values",
         x = "Windowed Nucleotide Diversity (π)",
         y = "Frequency") +
    theme_minimal()
  
  # Moving average (subsample if data is large)
  if (nrow(df) > 10000) {
    df_subset <- df %>% 
      slice_sample(n = 10000) %>% 
      arrange(BIN_START)
  } else {
    df_subset <- df %>% arrange(BIN_START)
  }
  
  # Calculate rolling mean using our custom function
  window_size <- max(50, nrow(df_subset) %/% 100)
  df_subset <- df_subset %>%
    mutate(rolling_pi = rolling_mean(PI, window_size))
  
  p3 <- ggplot(df_subset, aes(x = BIN_START)) +
    geom_line(aes(y = PI), alpha = 0.3, size = 0.5, color = "gray") +
    geom_line(aes(y = rolling_pi), color = "red", size = 1) +
    labs(title = paste("Nucleotide Diversity with Smoothing (window =", window_size, ")"),
         x = "Position",
         y = "π") +
    theme_minimal()
  
  # Save plots
  output_file_png1 <- file.path(output_dir, "windowed_pi_manhattan.png")
  output_file_png2 <- file.path(output_dir, "windowed_pi_distribution.png")
  output_file_png3 <- file.path(output_dir, "windowed_pi_smoothed.png")
  
  ggsave(output_file_png1, p1, width = 16, height = 6, dpi = 300)
  ggsave(output_file_png2, p2, width = 8, height = 6, dpi = 300)
  ggsave(output_file_png3, p3, width = 12, height = 6, dpi = 300)
  
  cat("Windowed pi plots saved to", dirname(output_file_png1), "\n")
}

# Main execution
main <- function() {
  sites_file <- commandArgs(trailingOnly = TRUE)[1]
  windowed_file <- commandArgs(trailingOnly = TRUE)[2]
  output_dir <- commandArgs(trailingOnly = TRUE)[3]
  
  cat("Starting nucleotide diversity plotting...\n")
  
  # Plot site-wise diversity
  plot_site_pi(sites_file, output_dir)
  
  # Plot windowed diversity
  plot_windowed_pi(windowed_file, output_dir)
  
  cat("Plotting completed!\n")
}

# Run main function
main()
EOF

echo "Running nucleotide diversity plotting script with R..."
Rscript plot_nucleotide_diversity.R "$SITES_PI_FILE" "$WINDOWED_PI_FILE" "$OUTPUT_DIR"

echo "Plotting completed. Results are saved in $OUTPUT_DIR"
