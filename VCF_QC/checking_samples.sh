#!/bin/bash
#SBATCH --job-name=checking_samples
#SBATCH --time=7-00:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=checking_samples_%j.log
#SBATCH --error=checking_samples_%j.err
#SBATCH --account=def-barrett
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

set -euo pipefail

SCRIPT_DIR="/home/paiges/scratch/Hamlets/scripts/PhyloP/my_PhyloP_scripts"
BASE_DIR="/home/paiges/scratch/Hamlets"
VCF_INPUT="${VCF_INPUT:-${BASE_DIR}/phyps2e_all.vcf.gz}"
POP_FILE="${POP_FILE:-${SCRIPT_DIR}/populations_template.tsv}"
LOAD_FILE="${LOAD_FILE:-${BASE_DIR}/genetic_load/genetic_load_per_sample.csv}"
OUTPUT_DIR="${OUTPUT_DIR:-${SCRIPT_DIR}/phase8_output/sample_qc}"

if [[ ! -f "${VCF_INPUT}" && "${VCF_INPUT}" == *.vcf.gz && -f "${VCF_INPUT%.gz}" ]]; then
    VCF_INPUT="${VCF_INPUT%.gz}"
fi

for input_file in "${VCF_INPUT}" "${POP_FILE}" "${LOAD_FILE}"; do
    if [[ ! -s "${input_file}" ]]; then
        echo "ERROR: Missing or empty input: ${input_file}" >&2
        exit 1
    fi
done

module load StdEnv/2023
module load r/4.6.1
mkdir -p "${OUTPUT_DIR}"

python3 "${SCRIPT_DIR}/checking_samples.py" \
    "${VCF_INPUT}" \
    "${POP_FILE}" \
    "${LOAD_FILE}" \
    "${OUTPUT_DIR}/per_sample_qc_metrics.csv"

Rscript "${SCRIPT_DIR}/checking_samples.R" \
    "${OUTPUT_DIR}/per_sample_qc_metrics.csv" \
    "${OUTPUT_DIR}"

for output_file in \
    per_sample_qc_metrics.csv \
    sample_mean_depth_by_species.png \
    sample_missingness_by_species.png \
    sample_heterozygosity_by_species.png \
    derived_allele_count_vs_mean_depth.png; do
    [[ -s "${OUTPUT_DIR}/${output_file}" ]] || {
        echo "ERROR: Expected output was not created: ${OUTPUT_DIR}/${output_file}" >&2
        exit 1
    }
done

echo "Sample QC metrics and plots written to ${OUTPUT_DIR}"
