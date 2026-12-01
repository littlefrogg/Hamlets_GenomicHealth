#!/bin/bash
#SBATCH --job-name=annotate_gerp
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --output=annotate_gerp_%j.log
#SBATCH --error=annotate_gerp_%j.err
#SBATCH --account=
#SBATCH --mail-type=ALL
#SBATCH --mail-user=

# Annotate the Phase 4 VCF with fish GERP RS scores.
# uses bcftools annotate to add the GERP_RS score from a BED file to the INFO field of the VCF.
# Input BED columns: CHROM, START, END, RS_score, NeutralRate
# Output INFO field: GERP_RS

set -euo pipefail

# ============================================================================
# Configuration
# ============================================================================

BASE_DIR="/home/paiges/scratch/Hamlets"
VCF_INPUT="${BASE_DIR}/phyps2e_all.snpeff.ancestral.vcf.gz"
CONSERVATION_BED="${BASE_DIR}/conservation_fish.bed.gz"
OUTPUT_VCF="${BASE_DIR}/phyps2e_all.snpeff.ancestral.gerp.vcf.gz"
WORK_DIR="${SLURM_TMPDIR:-/tmp}/gerp_annotate_${SLURM_JOB_ID:-manual}"

echo "=========================================="
echo "Annotate fish GERP RS scores"
echo "=========================================="
echo "Input VCF:         ${VCF_INPUT}"
echo "Conservation BED:  ${CONSERVATION_BED}"
echo "Output VCF:        ${OUTPUT_VCF}"
echo "Work directory:    ${WORK_DIR}"
echo "Timestamp:         $(date)"
echo "=========================================="

module load StdEnv/2023 bcftools

for f in "${VCF_INPUT}" "${CONSERVATION_BED}" "${CONSERVATION_BED}.tbi"; do
    [[ -s "${f}" ]] || { echo "ERROR: Missing or empty file: ${f}" >&2; exit 1; }
done

mkdir -p "${WORK_DIR}"
trap 'rm -rf "${WORK_DIR}"' EXIT

HEADER_FILE="${WORK_DIR}/gerp_header.txt"
ANNOT_BED="${WORK_DIR}/conservation_fish.RS_score.bed.gz"
cat > "${HEADER_FILE}" <<'EOF'
##INFO=<ID=GERP_RS,Number=1,Type=Float,Description="Fish GERP rejected-substitution score from the 467-fish alignment; higher positive values indicate stronger conservation">
EOF

# conservation_fish.bed.gz columns are CHROM, START, END, RS_score, NeutralRate.
zcat "${CONSERVATION_BED}" | awk 'BEGIN{OFS="\t"} NF >= 4 {print $1, $2, $3, $4}' | \
    bgzip -c > "${ANNOT_BED}"
tabix -f -p bed "${ANNOT_BED}"

bcftools annotate \
    --annotations "${ANNOT_BED}" \
    --columns CHROM,FROM,TO,INFO/GERP_RS \
    --header-lines "${HEADER_FILE}" \
    --output-type z \
    --output "${OUTPUT_VCF}" \
    "${VCF_INPUT}"

tabix -f -p vcf "${OUTPUT_VCF}"

TOTAL=$(bcftools view -H "${OUTPUT_VCF}" | wc -l)
ANNOTATED=$(bcftools query -f '%INFO/GERP_RS\n' "${OUTPUT_VCF}" | awk '$1 != "." && $1 != "" {n++} END{print n+0}')
echo "Variants with GERP_RS: ${ANNOTATED} / ${TOTAL}"
if [[ "${TOTAL}" -gt 0 ]]; then
    awk -v n="${ANNOTATED}" -v t="${TOTAL}" 'BEGIN{printf "Coverage: %.2f%%\n", 100*n/t}'
fi
echo "Sample GERP_RS values:"
bcftools query -f '%CHROM\t%POS\t%INFO/GERP_RS\n' "${OUTPUT_VCF}" | sed -n '1,3p'
echo "Fish GERP annotation complete: ${OUTPUT_VCF}"
exit 0

# ============================================================================
# Validation
# ============================================================================

for f in "${VCF_INPUT}" "${PHYLOP_BW}" "${FAI}"; do
    if [[ ! -f "${f}" ]]; then
        echo "ERROR: Missing file: ${f}" >&2
        if [[ "${f}" == "${PHYLOP_BW}" ]]; then
            echo "SOLUTION: Run Phase 2.5 conservation prep first" >&2
        fi
        exit 1
    fi
done

echo "✓ All input files present"

# ============================================================================
# Setup working directory
# ============================================================================

mkdir -p "${WORK_DIR}"
cd "${WORK_DIR}"

echo "✓ Working directory created"

# ============================================================================
# Stage 1: Per-chromosome variant extraction
# ============================================================================

echo ""
echo "Stage 1: Extracting variants by chromosome..."

module load samtools

# Get list of chromosomes from FAI
CHROMS=$(cut -f1 "${FAI}")
N_CHROMS=$(echo "${CHROMS}" | wc -l)

echo "Found ${N_CHROMS} chromosomes"

# Extract variants per chromosome
for CHROM in ${CHROMS}; do
    echo "  Processing ${CHROM}..."
    
    # Extract chromosome from VCF
    bcftools view -r "${CHROM}" "${VCF_INPUT}" -O v -o "${WORK_DIR}/${CHROM}.vcf"
    
    if [[ ! -s "${WORK_DIR}/${CHROM}.vcf" ]]; then
        # No variants on this chromosome; create empty VCF with header
        bcftools view -h "${VCF_INPUT}" > "${WORK_DIR}/${CHROM}.vcf"
    fi
done

echo "✓ Per-chromosome VCFs created"

# ============================================================================
# Stage 2: Get phyloP scores for each chromosome
# ============================================================================

echo ""
echo "Stage 2: Retrieving phyloP scores per chromosome..."

# Load ucsc-tools for bigWigAverageOverBed (or use bedtools if available)
module load ucsc-tools 2>/dev/null || module load bedtools 2>/dev/null || true

for CHROM in ${CHROMS}; do
    VCF_FILE="${WORK_DIR}/${CHROM}.vcf"
    
    if [[ ! -s "${VCF_FILE}" ]]; then
        continue
    fi
    
    echo "  Getting phyloP for ${CHROM}..."
    
    # Create BED file with variant positions (+/- 1 bp for scoring region)
    BED_FILE="${WORK_DIR}/${CHROM}.bed"
    grep -v '^#' "${VCF_FILE}" | \
        awk 'BEGIN{OFS="\t"} {print $1, $2-1, $2, NR}' \
        > "${BED_FILE}"
    
    if [[ ! -s "${BED_FILE}" ]]; then
        continue
    fi
    
    # Get phyloP scores using bigWigAverageOverBed
    SCORES_FILE="${WORK_DIR}/${CHROM}.scores"
    bigWigAverageOverBed "${PHYLOP_BW}" "${BED_FILE}" "${SCORES_FILE}" 2>/dev/null || {
        echo "WARNING: bigWigAverageOverBed failed for ${CHROM}; using default scores" >&2
        awk '{print $4, "0.0"}' "${BED_FILE}" > "${SCORES_FILE}"
    }
    
    # Create annotation file: tab-separated VCF position and phyloP score
    # Format for bcftools annotate: CHROM POS REF ALT phyloP_value
    ANNOT_FILE="${WORK_DIR}/${CHROM}.annot"
    grep -v '^#' "${VCF_FILE}" | \
        awk 'NR==FNR {phylop[$4]=$5; next} {print $1, $2, $4, $5, phylop[NR]}' \
        "${SCORES_FILE}" - \
        > "${ANNOT_FILE}"
    
done

echo "✓ phyloP scores retrieved"

# ============================================================================
# Stage 3: Add phyloP field to VCF headers
# ============================================================================

echo "Stage 3: Preparing header for phyloP annotation..."

HEADER_FILE="${WORK_DIR}/phylop_header.txt"
cat > "${HEADER_FILE}" <<'EOF'
##INFO=<ID=PHYLOP,Number=1,Type=Float,Description="phyloP conservation score (Zoonomia 241-mammal alignment, positive=conservation)">
EOF

echo "✓ Header created"

# ============================================================================
# Stage 4: Annotate each chromosome and reconcat
# ============================================================================

echo ""
echo "Stage 4: Annotating and concatenating chromosomes..."

# Create list of annotated VCFs to concatenate
VCFS_TO_CONCAT=""

for CHROM in ${CHROMS}; do
    VCF_FILE="${WORK_DIR}/${CHROM}.vcf"
    ANNOT_FILE="${WORK_DIR}/${CHROM}.annot"
    ANNOTATED_VCF="${WORK_DIR}/${CHROM}.phylop.vcf.gz"
    
    if [[ ! -s "${VCF_FILE}" ]]; then
        continue
    fi
    
    echo "  Annotating ${CHROM}..."
    
    if [[ -s "${ANNOT_FILE}" ]]; then
        # Annotate with bcftools
        bcftools annotate \
            -a "${ANNOT_FILE}" \
            -c CHROM,POS,REF,ALT,PHYLOP \
            -h "${HEADER_FILE}" \
            -o "${ANNOTATED_VCF}" \
            -O z \
            "${VCF_FILE}" 2>/dev/null || {
            # If annotation fails, just bgzip the VCF without phyloP
            bgzip -c "${VCF_FILE}" > "${ANNOTATED_VCF}"
        }
    else
        # No variants; just compress
        bgzip -c "${VCF_FILE}" > "${ANNOTATED_VCF}"
    fi
    
    tabix -p vcf "${ANNOTATED_VCF}"
    VCFS_TO_CONCAT="${VCFS_TO_CONCAT} ${ANNOTATED_VCF}"
done

echo "✓ Per-chromosome VCFs annotated"

# ============================================================================
# Stage 5: Concatenate
# ============================================================================

echo "Stage 5: Concatenating chromosomes..."

if [[ -z "${VCFS_TO_CONCAT}" ]]; then
    echo "ERROR: No annotated VCFs found" >&2
    exit 1
fi

# Create file list for bcftools concat
echo "${VCFS_TO_CONCAT}" | tr ' ' '\n' | grep -v '^$' > "${WORK_DIR}/vcf_list.txt"

bcftools concat -f "${WORK_DIR}/vcf_list.txt" -O z -o "${OUTPUT_VCF}"
tabix -p vcf "${OUTPUT_VCF}"

echo "✓ VCFs concatenated and indexed"

# ============================================================================
# QC: Verify phyloP annotation
# ============================================================================

echo ""
echo "QC: Checking phyloP annotation..."

PHYLOP_COUNT=$(zcat "${OUTPUT_VCF}" | grep -v '^#' | grep -c 'PHYLOP=' || echo 0)
TOTAL_COUNT=$(zcat "${OUTPUT_VCF}" | grep -v '^#' | wc -l)

echo "Variants with PHYLOP field: ${PHYLOP_COUNT} / ${TOTAL_COUNT}"

if [[ ${TOTAL_COUNT} -gt 0 ]]; then
    PCT=$((100 * PHYLOP_COUNT / TOTAL_COUNT))
    echo "Coverage: ${PCT}%"
fi

# Example PHYLOP values
echo ""
echo "Sample PHYLOP values:"
zcat "${OUTPUT_VCF}" | grep 'PHYLOP=' | head -3

# ============================================================================
# Cleanup
# ============================================================================

echo ""
echo "Cleaning up temporary files..."
cd /
rm -rf "${WORK_DIR}"

# ============================================================================
# Summary
# ============================================================================

echo ""
echo "=========================================="
echo "phyloP Annotation Complete"
echo "=========================================="
echo "Output VCF (Tier-D, complete): ${OUTPUT_VCF}"
echo ""
echo "Next step: Phase 6 (calculate genetic load)"
echo "Command: sbatch 06_calculate_load.sh"
echo "=========================================="

exit 0
