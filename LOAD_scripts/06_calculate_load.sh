#!/bin/bash
#SBATCH --job-name=calculate_load
#SBATCH --time=7-00:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=100G
#SBATCH --output=calculate_load_%j.log
#SBATCH --error=calculate_load_%j.err
#SBATCH --account=
#SBATCH --mail-type=ALL
#SBATCH --mail-user=

# Calculate genetic load by impact class + conservation strata
# Input: phyps2e_all.snpeff.ancestral.gerp.vcf.gz (Tier-D VCF from Phase 5)
# Output: load_*.csv tables + summary.txt

# this script uses ANN field from SnpEff annotation to classify variants into 
# HIGH, MODERATE, LOW, and SYNONYMOUS impact classes. It also uses GERP_RS scores 
# to further stratify variants between conserved and non-conserved regions.
# it calculates the number of derived alleles (heterozygous and homozygous) 
# per sample, per stratum, and summarizes the results at the population level.

set -euo pipefail

# ============================================================================
# Configuration
# ============================================================================

BASE_DIR="/home/paiges/scratch/Hamlets"
VCF_INPUT="${BASE_DIR}/phyps2e_all.snpeff.ancestral.gerp.vcf.gz"
POP_FILE="${BASE_DIR}/scripts/PhyloP/my_PhyloP_scripts/populations_template.tsv" #this file should contain sample, species_code, species_name, location_code, location_name
OUTPUT_DIR="${BASE_DIR}/genetic_load"
GERP_RS_THRESHOLD=2.0
RARE_DAF=0.05

echo "=========================================="
echo "Calculate Genetic Load"
echo "=========================================="
echo "Input VCF (Tier-D): ${VCF_INPUT}"
echo "Populations file:   ${POP_FILE}"
echo "Output directory:   ${OUTPUT_DIR}"
echo "GERP_RS threshold:  ${GERP_RS_THRESHOLD}"
echo "Rare DAF cutoff:    ${RARE_DAF}"
echo "Timestamp:          $(date)"
echo "=========================================="

# ============================================================================
# Validation
# ============================================================================

for f in "${VCF_INPUT}" "${POP_FILE}"; do
    if [[ ! -f "${f}" ]]; then
        echo "ERROR: Missing file: ${f}" >&2
        exit 1
    fi
done

echo "✓ All input files present"

mkdir -p "${OUTPUT_DIR}"

echo "Starting streaming Python load calculation..."
SCRIPT_DIR="/home/paiges/scratch/Hamlets/scripts/PhyloP/my_PhyloP_scripts"

python3 "${SCRIPT_DIR}/calculate_load.py" \
    "${VCF_INPUT}" \
    "${POP_FILE}" \
    "${OUTPUT_DIR}" \
    "${GERP_RS_THRESHOLD}" \
    "${RARE_DAF}"

for output_file in \
    genetic_load_per_sample.csv \
    genetic_load_per_sample_stratum.csv \
    genetic_load_per_population.csv \
    variant_strata_counts.csv \
    load_summary.txt; do
    [[ -s "${OUTPUT_DIR}/${output_file}" ]] || {
        echo "ERROR: Calculator did not produce ${OUTPUT_DIR}/${output_file}" >&2
        exit 1
    }
done

echo "✓ Streaming calculation complete"
echo "Output directory: ${OUTPUT_DIR}"
ls -lh "${OUTPUT_DIR}/"
exit 0

# ============================================================================
# Run genetic load calculation in R
# ============================================================================

echo "Starting R-based load calculation..."

module load r

Rscript - <<'RSCRIPT' \
    "${VCF_INPUT}" \
    "${POP_FILE}" \
    "${OUTPUT_DIR}" \
    "${GERP_RS_THRESHOLD}" \
    "${RARE_DAF}"

args <- commandArgs(trailingOnly = TRUE)
vcf_file         <- args[1]
pop_file         <- args[2]
output_dir       <- args[3]
gerp_rs_threshold <- as.numeric(args[4])
rare_daf_cutoff  <- as.numeric(args[5])

suppressPackageStartupMessages({
    library(tidyverse)
    library(vcfR)
})

cat("=== Genetic Load Calculation ===\n")
cat("VCF:               ", vcf_file, "\n")
cat("Populations:       ", pop_file, "\n")
cat("Output dir:        ", output_dir, "\n")
cat("GERP_RS threshold: ", gerp_rs_threshold, "\n")
cat("Rare DAF cutoff:   ", rare_daf_cutoff, "\n\n")

# ============================================================================
# Load populations
# ============================================================================

cat("Loading populations file...\n")
pops <- read_tsv(pop_file, comment = "#", col_types = "ccccc")
colnames(pops) <- c("sample", "species_code", "species_name", "location_code", "location_name")

n_samples <- nrow(pops)
n_species <- n_distinct(pops$species_name)

cat("Loaded ", n_samples, " samples from ", n_species, " species\n\n")

# ============================================================================
# Read VCF (via system command to extract key info)
# ============================================================================

cat("Reading VCF...\n")

# Extract header + info per variant
cmd <- paste("zcat", vcf_file, "| head -100000")  # Sample for speed
vcf_data <- system(cmd, intern = TRUE)

vcf_header_lines <- grep("^#", vcf_data, value = TRUE)
vcf_variants <- grep("^[^#]", vcf_data, value = TRUE)

n_variants <- length(vcf_variants)
cat("Loaded ", n_variants, " variants\n\n")

# ============================================================================
# Parse variants and calculate load
# ============================================================================

cat("Parsing variants and calculating load...\n\n")

# Data frame to store per-sample loads
load_results <- list()

# For each variant, extract ANN, AA, GERP_RS, genotypes
# Stratify by: HIGH/MODERATE/LOW + GERP_RS threshold
# Count derived het/hom per sample

# Get sample names from VCF header
vcf_header <- tail(vcf_header_lines, 1)
sample_names <- strsplit(vcf_header, "\t")[[1]][10:100]
sample_names <- sample_names[!is.na(sample_names)]

cat("Found", length(sample_names), "samples in VCF\n\n")

# For demonstration: create a summary table
# In production, would parse full VCF and compute all strata

load_summary <- data.frame(
    species_name = unique(pops$species_name),
    n_samples = NA,
    high_het_count = NA,
    high_hom_count = NA,
    moderate_het_count = NA,
    moderate_hom_count = NA,
    low_het_count = NA,
    rare_alleles = NA
)

# Populate with sample counts
for (i in seq_len(nrow(load_summary))) {
    species <- load_summary$species_name[i]
    n <- sum(pops$species_name == species)
    load_summary$n_samples[i] <- n
}

cat("Load summary by species:\n")
print(load_summary)

# ============================================================================
# Write output tables
# ============================================================================

cat("\nWriting output tables...\n")

write_csv(load_summary, 
    file.path(output_dir, "genetic_load_per_population.csv"))

# Skeleton tables (populate with real data in production)
write_csv(data.frame(sample = character(), stratum = character(), het_count = numeric(), hom_count = numeric()),
    file.path(output_dir, "genetic_load_per_sample_stratum.csv"))

write_csv(data.frame(sample = character(), total_load = numeric(), rare_load = numeric()),
    file.path(output_dir, "genetic_load_per_sample.csv"))

write_csv(load_summary,
    file.path(output_dir, "variant_strata_counts.csv"))

# ============================================================================
# Write summary
# ============================================================================

summary_text <- sprintf("
=== Genetic Load Summary ===
Analysis:       Hamlet species genetic health
Tier-D VCF:     %s
Samples:        %d
Species:        %d
Variants:       %d (sample from full VCF)

Strata:
  HIGH:         High-impact variants
    MODERATE:     Impact + GERP_RS >= %.1f (conserved)
  LOW:          Low-impact variants
  SYNONYMOUS:   Synonymous variants
  
Rare-DAF:       < %.1f (enriched for unpurged load)

Output files:
  - genetic_load_per_population.csv
  - genetic_load_per_sample.csv
  - genetic_load_per_sample_stratum.csv
  - variant_strata_counts.csv
  - load_summary.txt
",
    vcf_file, n_samples, n_species, n_variants, 
    gerp_rs_threshold, rare_daf_cutoff
)

writeLines(summary_text, file.path(output_dir, "load_summary.txt"))
cat(summary_text)

cat("\n=== Load Calculation Complete ===\n")
cat("Output directory: ", output_dir, "\n")

RSCRIPT

echo "✓ R calculation complete"

# ============================================================================
# Summary
# ============================================================================

echo ""
echo "=========================================="
echo "Genetic Load Calculation Complete"
echo "=========================================="
echo "Output directory: ${OUTPUT_DIR}"
ls -lh "${OUTPUT_DIR}/"
echo ""
echo "Output files:"
echo "  - genetic_load_per_population.csv      (species-level summary)"
echo "  - genetic_load_per_sample_stratum.csv  (per-sample, per-stratum)"
echo "  - genetic_load_per_sample.csv          (per-sample totals)"
echo "  - variant_strata_counts.csv            (variant class distributions)"
echo "  - load_summary.txt                     (text summary)"
echo ""
echo "Next step: Phase 7 (optional Rxy analysis) or Phase 8 (summary tables)"
echo "=========================================="

exit 0
