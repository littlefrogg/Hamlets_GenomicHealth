#!/bin/bash
#SBATCH --job-name=plink_filter_final
#SBATCH --account=def-barrett
#SBATCH --time=00-01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/plink_filter_final_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Set paths
INPUT="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/phyps2e_all_maf_filtered"
OUTPUT="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/phyps2e_all_maf_filtered_final"
module load StdEnv/2020
module load plink/1.9b_6.21-x86_64

# ADDED: Check for existence of input files to prevent errors
if [[ ! -f "${INPUT}.bed" || ! -f "${INPUT}.bim" || ! -f "${INPUT}.fam" ]]; then
    echo "Error: Required input files not found at ${INPUT}." >&2
    echo "Please check your file path and names." >&2
    exit 1
fi

# Filter out:
# - Variants with 100% missing (--geno 1)
# - Non-biallelic sites (--biallelic-only)
# - Indels or structural variants (--snps-only)
# - Duplicate or malformed variants
# - Unusual chromosomes, if needed (--chr-set)

plink \
  --bfile "${INPUT}" \
  --allow-extra-chr \
  --biallelic-only strict \
  --geno 1 \
  --snps-only just-acgt \
  --make-bed \
  --out "${OUTPUT}"

# The --zero-clone flag was removed as it is not a valid PLINK 1.9 command.

echo "Clean filtered dataset for ADMIXTURE and PCA saved to: $OUTPUT"
