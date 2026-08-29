#!/bin/bash
#SBATCH --job-name=polarize_ancestral
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=polarize_ancestral_%j.log
#SBATCH --account=def-barrett
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Polarize VCF by ancestral alleles using BED file from conservation prep
# Input: phyps2e_all.snpeff.vcf.gz (from Phase 3)
# Conservation: ancestral_alleles.bed.gz (from Phase 2.5)
# Output: phyps2e_all.snpeff.ancestral.vcf.gz (add INFO/AA field)

set -euo pipefail

# ============================================================================
# Configuration
# ============================================================================

BASE_DIR="/home/paiges/scratch/Hamlets"
VCF_INPUT="${BASE_DIR}/phyps2e_all.snpeff.vcf.gz"
ANCESTRAL_BED="${BASE_DIR}/ancestral_alleles.bed.gz"
OUTPUT_VCF="${BASE_DIR}/phyps2e_all.snpeff.ancestral.vcf.gz"

echo "=========================================="
echo "Polarize Ancestral Alleles"
echo "=========================================="
echo "Input VCF:         ${VCF_INPUT}"
echo "Ancestral BED:     ${ANCESTRAL_BED}"
echo "Output VCF:        ${OUTPUT_VCF}"
echo "Timestamp:         $(date)"
echo "=========================================="

# ============================================================================
# Validation
# ============================================================================

if [[ ! -f "${VCF_INPUT}" ]]; then
    echo "ERROR: Input VCF not found: ${VCF_INPUT}" >&2
    echo "SOLUTION: Run Phase 3 first (sbatch 03_annotate_snpeff.sh)" >&2
    exit 1
fi

if [[ ! -f "${ANCESTRAL_BED}" ]]; then
    echo "ERROR: Ancestral BED not found: ${ANCESTRAL_BED}" >&2
    echo "SOLUTION: Run Phase 2.5 conservation prep first" >&2
    exit 1
fi

if [[ ! -f "${ANCESTRAL_BED}.tbi" ]]; then
    echo "WARNING: Ancestral BED not indexed; indexing now..."
    module load samtools
    tabix -p bed "${ANCESTRAL_BED}"
fi

echo "✓ All input files present"

# ============================================================================
# Create header for AA annotation
# ============================================================================

echo "Creating annotation header..."

cat > /tmp/aa_header_${SLURM_JOB_ID}.txt <<'EOF'
##INFO=<ID=AA,Number=1,Type=String,Description="Ancestral allele (from Zoonomia-derived alignment; ref=ancestral, alt=derived)">
EOF

echo "✓ Header created"

# ============================================================================
# Annotate VCF with AA field from BED
# ============================================================================

echo "Annotating with ancestral alleles..."

module load samtools

# Strategy: Extract AA from BED using bcftools annotate
# BED format: CHROM START END REF ALT ANCESTRAL_ALLELE
# VCF requires: INFO/AA field

# Create temporary BED with INFO field format
TEMP_BED="/tmp/aa_annotation_${SLURM_JOB_ID}.bed"

# Convert BED to VCF-compatible format for bcftools annotate
# BED: chrom start end ref alt ancestral_allele
# VCF annotation input: chrom start end aa_value (space-separated)
zcat "${ANCESTRAL_BED}" | \
    awk 'BEGIN{OFS="\t"} {print $1, $2, $3, $6}' \
    > "${TEMP_BED}"

echo "✓ Converted BED to annotation format"

# Annotate VCF
bcftools annotate \
    -a "${TEMP_BED}" \
    -c CHROM,FROM,TO,AA \
    -h /tmp/aa_header_${SLURM_JOB_ID}.txt \
    -o "${OUTPUT_VCF}" \
    -O z \
    "${VCF_INPUT}"

tabix -p vcf "${OUTPUT_VCF}"

echo "✓ VCF annotated and indexed"

# ============================================================================
# QC: verify AA field added
# ============================================================================

echo ""
echo "QC: Checking AA annotation..."

AA_COUNT=$(zcat "${OUTPUT_VCF}" | grep -v '^#' | grep -c 'AA=' || echo 0)
TOTAL_COUNT=$(zcat "${OUTPUT_VCF}" | grep -v '^#' | wc -l)

echo "Variants with AA field: ${AA_COUNT} / ${TOTAL_COUNT}"

if [[ ${TOTAL_COUNT} -gt 0 ]]; then
    PCT=$((100 * AA_COUNT / TOTAL_COUNT))
    echo "Coverage: ${PCT}%"
fi

# ============================================================================
# Cleanup
# ============================================================================

rm -f "${TEMP_BED}" /tmp/aa_header_${SLURM_JOB_ID}.txt

# ============================================================================
# Summary
# ============================================================================

echo ""
echo "=========================================="
echo "Ancestral Allele Polarization Complete"
echo "=========================================="
echo "Output VCF (Tier-D, step 1/2): ${OUTPUT_VCF}"
echo ""
echo "Next step: Phase 5 (annotate phyloP)"
echo "Command: sbatch 05_annotate_phylop.sh"
echo "=========================================="

exit 0
