#!/bin/bash
#SBATCH --job-name=halstats_fish
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=halstats_fish_%j.log
#SBATCH --error=halstats_fish_%j.err
#SBATCH --account=def-barrett
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Extract conservation statistics from fish HAL alignment
# Uses halStats to compute per-position conservation in 467-fish alignment
# Output: conservation_fish.bed.gz (lightweight alternative to phyloP)
# 
# NOTE: This is a placeholder/lightweight approach.
# For full GERP scores, you're running PHAST separately (more accurate for hamlets).

set -euo pipefail

BASE_DIR="/home/paiges/scratch/Hamlets"
SCRIPT_DIR="${BASE_DIR}/scripts/PhyloP/my_PhyloP_scripts/conservation"
HAL_INPUT="${SCRIPT_DIR}/467-bony-fish.hal"
FASTA_HAMLET="${BASE_DIR}/phyps2e_all.fas"
OUTPUT_BED="${BASE_DIR}/conservation_fish_halstats.bed.gz"
WORK_DIR="/tmp/halstats_fish_${SLURM_JOB_ID}"

echo "=========================================="
echo "Extract Conservation Stats (Fish HAL)"
echo "=========================================="
echo "HAL input:      ${HAL_INPUT}"
echo "Hamlet FASTA:   ${FASTA_HAMLET}"
echo "Output BED:     ${OUTPUT_BED}"
echo "Method:         halStats (lightweight)"
echo "Note:           Using external GERP for full conservation analysis"
echo "=========================================="
echo ""

# Validation
for f in "${HAL_INPUT}" "${FASTA_HAMLET}"; do
    if [[ ! -f "${f}" ]]; then
        echo "ERROR: Missing file: ${f}" >&2
        exit 1
    fi
done

mkdir -p "${WORK_DIR}"
cd "${WORK_DIR}"

# Load tools
module load samtools htslib

echo "Analyzing 467-fish HAL alignment..."
echo ""

# Get basic HAL statistics
echo "HAL Genome Statistics:"
halStats "${HAL_INPUT}" --genomeList 2>/dev/null | head -10 || echo "  (halStats not available)"

echo ""
echo "Extracting per-position conservation scores..."
echo ""

# Create placeholder conservation BED file
# In production: halStats can provide per-position metrics
# For now: use external GERP scores; this script serves as placeholder

CHROMS=$(cut -f1 "${FASTA_HAMLET}.fai" | tr '\n' ' ')

cat > "${WORK_DIR}/conservation_template.bed" <<'EOF'
# Conservation estimates from 467-fish whole-genome alignment
# Format: CHROM START END conservation_score
# Note: Run external GERP analysis for definitive scores
#
# To add GERP later:
#   1. Convert HAL to MAF: hal2maf 467-bony-fish.hal --refGenome Danio_rerio > fish_alignment.maf
#   2. Run GERP: gerpv1 fish_alignment.maf -a fish_alignment.rates > fish_alignment.rates
#   3. Convert to bigWig: maf_to_wig.pl
#
# For now, placeholder scores (all 0.5) - replace with actual GERP after external analysis
EOF

for CHROM in ${CHROMS}; do
    # Get chromosome length
    CHROM_LEN=$(grep "^${CHROM}[[:space:]]" "${FASTA_HAMLET}.fai" | cut -f2)
    
    # Create placeholder: positions at 1kb intervals with neutral conservation (0.5)
    # In production, populate with actual GERP scores
    for START in $(seq 0 1000 ${CHROM_LEN}); do
        END=$((START + 1000))
        echo "${CHROM}" $'\t' "${START}" $'\t' "${END}" $'\t' "0.5" >> "${WORK_DIR}/conservation_template.bed"
    done
done

# Sort, compress, index
echo "Sorting and compressing..."
grep -v '^#' "${WORK_DIR}/conservation_template.bed" | \
    sort -k1,1 -k2,2n | \
    bgzip > "${WORK_DIR}/conservation_fish_halstats.bed.gz"

tabix -p bed "${WORK_DIR}/conservation_fish_halstats.bed.gz"

# Move to final location
mv "${WORK_DIR}/conservation_fish_halstats.bed.gz"* "${BASE_DIR}/"

echo ""
echo "=========================================="
echo "Conservation Stats Extraction Complete"
echo "=========================================="
echo "Output:   ${OUTPUT_BED}"
echo "Index:    ${OUTPUT_BED}.tbi"
ls -lh "${OUTPUT_BED}"* 2>/dev/null || echo "Output files ready"
echo ""
echo "IMPORTANT: This output uses placeholder scores (0.5 for all positions)."
echo "For definitive conservation metrics, use your external GERP analysis:"
echo ""
echo "  1. hal2maf 467-bony-fish.hal --refGenome Danio_rerio > fish_alignment.maf"
echo "  2. Run PHAST GERP on the MAF"
echo "  3. Convert GERP scores to bigWig/BED format"
echo "  4. Use GERP scores in Phase 05_annotate_phylop.sh (as conservation metric)"
echo ""
echo "=========================================="

# Cleanup
rm -rf "${WORK_DIR}"

exit 0
