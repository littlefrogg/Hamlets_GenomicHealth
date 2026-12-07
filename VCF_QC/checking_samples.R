#!/usr/bin/env Rscript

# This script generates plots from the metrics CSV without rerunning VCF processing.
# can be run on its own with a metrics CSV from a previous run

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) {
    stop("Usage: checking_samples.R [METRICS_CSV [OUTPUT_DIR]]")
}

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) > 0L) {
    script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[[1]])))
} else {
    script_dir <- getwd()
}

default_output_dir <- file.path(script_dir, "phase8_output", "sample_qc")
metrics_path <- if (length(args) >= 1L) {
    args[[1]]
} else {
    file.path(default_output_dir, "per_sample_qc_metrics.csv")
}
output_dir <- if (length(args) >= 2L) args[[2]] else dirname(metrics_path)

if (!file.exists(metrics_path) || file.info(metrics_path)$size == 0) {
    stop("Metrics CSV is missing or empty: ", metrics_path)
}

if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required. Load an R module that provides it.")
}

if (!dir.exists(output_dir) &&
    !dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)) {
    stop("Could not create output directory: ", output_dir)
}

metrics <- read.csv(metrics_path, stringsAsFactors = FALSE)
required <- c(
    "sample", "species_name", "mean_depth", "missingness_pct",
    "heterozygosity_pct", "total_derived_alleles"
)
if (!all(required %in% names(metrics))) {
    stop("Metrics CSV is missing required columns: ",
         paste(setdiff(required, names(metrics)), collapse = ", "))
}

metrics$species_name <- factor(metrics$species_name, levels = sort(unique(metrics$species_name)))
species_levels <- levels(metrics$species_name)
sample_sizes <- table(metrics$species_name)
species_labels <- setNames(
    paste0(species_levels, " (n=", as.integer(sample_sizes[species_levels]), ")"),
    species_levels
)
custom_colors <- c(
    "aberrans" = "#DFDF8D", "affinis" = "#FFB1D8", "atlahua" = "#5C7A1E",
    "castroaguirrei" = "#E3280D", "chlorurus" = "#8B4513", "ecosur" = "#FFBF70", "espinosai" = "#e93e95",
    "floridae" = "#A155E7", "gemma" = "#1E90FF", "gummigutta" = "#F99729",
    "guttavarius" = "#FFEA00", "indigo" = "#22198E", "liberte" = "#C3A8DC",
    "maya" = "#7196AE", "nigricans" = "#333333", "providencianus" = "#8BCF4C",
    "puella" = "#E48175", "randallorum" = "#8AC3BA", "unicolor" = "#4F6D7A",
    "Hypoplectrus" = "#B3B3B3", "Hypoplectrus_sp1" = "#B3B3B3"
)
missing_colors <- setdiff(species_levels, names(custom_colors))
if (length(missing_colors) > 0L) {
    stop("No custom color defined for species: ", paste(missing_colors, collapse = ", "))
}
species_colors <- custom_colors[species_levels]

save_metric_plot <- function(metric, filename, y_label) {
    plot_data <- metrics[is.finite(metrics[[metric]]), , drop = FALSE]
    if (nrow(plot_data) == 0L) {
        stop("No finite values available for ", metric)
    }
    plot <- ggplot2::ggplot(
        plot_data,
        ggplot2::aes(x = species_name, y = .data[[metric]], color = species_name)
    ) +
        ggplot2::geom_point(
            position = ggplot2::position_jitter(width = 0.18, height = 0),
            alpha = 0.7,
            size = 1.5
        ) +
        ggplot2::scale_x_discrete(labels = species_labels) +
        ggplot2::scale_color_manual(values = species_colors, labels = species_labels) +
        ggplot2::coord_flip() +
        ggplot2::labs(x = NULL, y = y_label, color = "Species") +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(legend.position = "none")
    ggplot2::ggsave(
        file.path(output_dir, filename),
        plot,
        width = 10,
        height = max(6, min(12, 0.35 * length(species_levels) + 2)),
        dpi = 300
    )
    message("Wrote ", filename)
}

save_metric_plot("mean_depth", "sample_mean_depth_by_species.png",
                 "Mean per-sample depth (DP)")
save_metric_plot("missingness_pct", "sample_missingness_by_species.png",
                 "Missing genotypes at VCF records (%)")
save_metric_plot("heterozygosity_pct", "sample_heterozygosity_by_species.png",
                 "Heterozygous genotypes among called genotypes (%)")

plot_data <- metrics[
    is.finite(metrics$mean_depth) & is.finite(metrics$total_derived_alleles),
    ,
    drop = FALSE
]
if (nrow(plot_data) == 0L) {
    stop("No finite depth and derived-allele values available for the scatter plot")
}
derived_plot <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(
        x = mean_depth,
        y = total_derived_alleles,
        color = species_name
    )
) +
    ggplot2::geom_point(alpha = 0.75, size = 1.7) +
    ggplot2::scale_color_manual(values = species_colors, labels = species_labels) +
    ggplot2::labs(
        x = "Mean per-sample depth (DP)",
        y = "Derived allele count",
        color = "Species"
    ) +
    ggplot2::theme_minimal(base_size = 11)
ggplot2::ggsave(
    file.path(output_dir, "derived_allele_count_vs_mean_depth.png"),
    derived_plot,
    width = 9,
    height = 6,
    dpi = 300
)
message("Wrote derived_allele_count_vs_mean_depth.png")
