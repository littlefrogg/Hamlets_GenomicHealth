#!/bin/bash
#SBATCH --job-name=snpeff_annotate
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=snpeff_annotate_%j.log
#SBATCH --error=snpeff_annotate_%j.err
#SBATCH --account=def-barrett
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# SnpEff functional impact annotation on hamlet VCF
# Adds INFO/ANN field with HIGH/MODERATE/LOW/SYNONYMOUS impact classes
# Input: phyps2e_all.vcf (uncompressed, indexed)
# Database: from Phase 2 (02_build_snpeff_db.sh)
# Output: phyps2e_all.snpeff.vcf.gz (Tier-C VCF)

set -euo pipefail
set -x 

# ============================================================================
# Configuration
# ============================================================================

BASE_DIR="/home/paiges/scratch/Hamlets"
VCF_INPUT="${BASE_DIR}/phyps2e_all.vcf"
DB_DIR="${BASE_DIR}/snpeff_data"
DB_CONFIG="${DB_DIR}/snpeff.config"
DB_NAME="Hypoplectrus_custom"
OUTPUT_VCF="${BASE_DIR}/phyps2e_all.snpeff.vcf.gz"

echo "=========================================="
echo "SnpEff Annotation"
echo "=========================================="
echo "VCF input:      ${VCF_INPUT}"
echo "SnpEff DB:      ${DB_DIR}/"
echo "DB name:        ${DB_NAME}"
echo "Output VCF:     ${OUTPUT_VCF}"
echo "Timestamp:      $(date)"
echo "=========================================="

# ============================================================================
# Validation
# ============================================================================

# FIX 1: Look for genes.gff instead of genes.gtf
for f in "${VCF_INPUT}" "${DB_CONFIG}" "${DB_DIR}/${DB_NAME}/genes.gff"; do
    if [[ ! -f "${f}" ]]; then
        echo "ERROR: Missing file ${f}" >&2
        echo "SOLUTION: Did Phase 2 complete? Run: sbatch 02_build_snpeff_db.sh" >&2
        exit 1
    fi
done

echo "✓ All input files present"

# ============================================================================
# Load SnpEff from the module system
# ============================================================================

module load snpeff/5.2
module load samtools
module load htslib

SNPEFF_JAR="${EBROOTSNPEFF}/snpEff.jar"

if [[ ! -f "${SNPEFF_JAR}" ]]; then
    echo "ERROR: snpEff jar is not available after loading the module: ${SNPEFF_JAR}" >&2
    exit 1
fi

if ! command -v java &>/dev/null; then
    echo "ERROR: java is not available after loading the module" >&2
    exit 1
fi

echo "✓ snpEff module loaded"
echo "✓ snpEff jar: ${SNPEFF_JAR}"

# ============================================================================
# Stage 1: Annotate with SnpEff
# ============================================================================

echo ""
echo "Stage 1: Running SnpEff annotation..."

TEMP_VCF="${SLURM_TMPDIR}/snpeff_annotated_${SLURM_JOB_ID}.vcf"

# FIX 3: Pass -Xmx14g explicitly to prevent OutOfMemoryError
java -Xmx14g -jar "${SNPEFF_JAR}" \
    -v \
    -c "${DB_CONFIG}" \
    -dataDir "${DB_DIR}" \
    -stats "${SLURM_TMPDIR}/snpeff_stats_${SLURM_JOB_ID}.html" \
    "${DB_NAME}" \
    "${VCF_INPUT}" \
    > "${TEMP_VCF}" 2>"${BASE_DIR}/snpeff_err_${SLURM_JOB_ID}.txt"

if [[ ! -f "${TEMP_VCF}" ]] || [[ ! -s "${TEMP_VCF}" ]]; then
    echo "ERROR: SnpEff annotation failed. Check: ${BASE_DIR}/snpeff_err_${SLURM_JOB_ID}.txt" >&2
    exit 1
fi

echo "✓ SnpEff annotation complete"
echo "  Temporary VCF: ${TEMP_VCF}"

# ============================================================================
# Stage 2: Compress and index
# ============================================================================

echo "Stage 2: Compressing and indexing..."

bgzip -c "${TEMP_VCF}" > "${OUTPUT_VCF}"
tabix -p vcf "${OUTPUT_VCF}"

echo "✓ VCF compressed and indexed"
echo "  Output: ${OUTPUT_VCF}"
echo "  Index:  ${OUTPUT_VCF}.tbi"

# ============================================================================
# Stage 3: QC summary
# ============================================================================

echo "Stage 3: QC summary..."

# FIX 2: Correct fields[3] for Annotation_Impact in SnpEff ANN schema
echo ""
echo "Variants by impact class:"
zcat "${OUTPUT_VCF}" | \
    grep -v '^#' | \
    awk -F'\t' '{
        if ($8 ~ /ANN=/) {
            split($8, info, ";");
            for (i in info) {
                if (info[i] ~ /^ANN=/) {
                    ann = info[i];
                    gsub(/^ANN=/, "", ann);
                    # Split multiple sub-annotations by comma first
                    split(ann, sub_anns, ",");
                    for (j in sub_anns) {
                        split(sub_anns[j], fields, "|");
                        impact = fields[3];  # Impact level (HIGH, MODERATE, LOW, MODIFIER)
                        if (impact != "") print impact;
                    }
                }
            }
        }
    }' | \
    sort | uniq -c | sort -rn

TOTAL_VARS=$(zcat "${OUTPUT_VCF}" | grep -c -v '^#' || echo 0)
ANNOTATED_VARS=$(zcat "${OUTPUT_VCF}" | grep -v '^#' | grep -c 'ANN=' || echo 0)

echo ""
echo "Total variants:      ${TOTAL_VARS}"
echo "Annotated variants:  ${ANNOTATED_VARS}"
if [[ ${TOTAL_VARS} -gt 0 ]]; then
    PCT=$((100 * ANNOTATED_VARS / TOTAL_VARS))
    echo "Annotation rate:     ${PCT}%"
fi

# ============================================================================
# Cleanup
# ============================================================================

echo ""
echo "Cleaning up temporary files..."
rm -f "${TEMP_VCF}"

# ============================================================================
# Summary
# ============================================================================

echo ""
echo "=========================================="
echo "SnpEff Annotation Complete"
echo "=========================================="
echo "Output VCF (Tier-C): ${OUTPUT_VCF}"
echo "=========================================="

exit 0
