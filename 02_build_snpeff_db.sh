#!/bin/bash
#SBATCH --job-name=snpeff_db_build
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=80G
#SBATCH --output=snpeff_db_build_%j.log
#SBATCH --error=snpeff_db_build_%j.err
#SBATCH --account=def-barrett
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Build a custom SnpEff database for hamlets from HP.annotation.named.gff
# Adapted from eric's build_snpeff_db.nf
# Input: Reference FASTA + annotation GFF
# Output: snpeff_data/ directory + snpeff.config

set -euo pipefail

# ============================================================================
# Configuration
# ============================================================================

BASE_DIR="/home/paiges/scratch/Hamlets"
FASTA="${BASE_DIR}/HP_genome_unmasked_01.LGrenamed.fna"
GFF="${BASE_DIR}/HP.annotation.named.gff"
OUTPUT_DIR="${BASE_DIR}/snpeff_data"
DB_NAME="Hypoplectrus_custom"

echo "=========================================="
echo "SnpEff Database Build"
echo "=========================================="
echo "FASTA:       ${FASTA}"
echo "GFF:         ${GFF}"
echo "Output:      ${OUTPUT_DIR}"
echo "DB Name:     ${DB_NAME}"
echo "Timestamp:   $(date)"
echo "=========================================="

# ============================================================================
# Validation
# ============================================================================

for f in "${FASTA}" "${GFF}"; do
    if [[ ! -f "${f}" ]]; then
        echo "ERROR: Missing file ${f}" >&2
        exit 1
    fi
done

if [[ ! -f "${FASTA}.fai" ]]; then
    echo "ERROR: FASTA not indexed. Run: samtools faidx ${FASTA}" >&2
    exit 1
fi

echo "✓ All input files present and indexed"

# ============================================================================
# Validate chromosome-name overlap between FASTA and GFF
# ============================================================================

echo "Checking FASTA/GFF chromosome name overlap..."

FASTA_NAMES=$(cut -f1 "${FASTA}.fai" | sort -u)
GFF_NAMES=$(grep -v '^#' "${GFF}" | cut -f1 | sort -u)

OVERLAP_COUNT=$(comm -12 <(echo "${FASTA_NAMES}") <(echo "${GFF_NAMES}") | wc -l)
GFF_COUNT=$(echo "${GFF_NAMES}" | wc -l)

echo "  FASTA sequences:      $(echo "${FASTA_NAMES}" | wc -l)"
echo "  GFF chromosomes:      ${GFF_COUNT}"
echo "  Overlapping names:    ${OVERLAP_COUNT}"

if [[ "${OVERLAP_COUNT}" -eq 0 ]]; then
    echo "ERROR: Zero chromosome names in common between FASTA and GFF." >&2
    exit 1
fi

if [[ "${OVERLAP_COUNT}" -lt "${GFF_COUNT}" ]]; then
    echo "WARNING: Only ${OVERLAP_COUNT}/${GFF_COUNT} GFF chromosomes have a matching FASTA sequence." >&2
fi

echo "✓ Chromosome names overlap sufficiently to proceed"

# ============================================================================
# Setup directories & copy reference sequences
# ============================================================================

mkdir -p "${OUTPUT_DIR}/${DB_NAME}"
mkdir -p "${OUTPUT_DIR}/genomes"

echo "Copying reference sequences..."
cp "${FASTA}" "${OUTPUT_DIR}/genomes/${DB_NAME}.fa"
cp "${FASTA}" "${OUTPUT_DIR}/${DB_NAME}/sequences.fa"
cp "${GFF}" "${OUTPUT_DIR}/${DB_NAME}/genes.gff"

echo "✓ Files prepared in ${OUTPUT_DIR}/${DB_NAME}/"

# ============================================================================
# Create SnpEff config
# ============================================================================

echo "Creating SnpEff config..."

cat > "${OUTPUT_DIR}/snpeff.config" <<EOCONFIG
# SnpEff configuration for Hypoplectrus custom database
# Set data.dir to current directory since execution runs inside OUTPUT_DIR
data.dir = .

databases = ${DB_NAME}

${DB_NAME}.genome = Hypoplectrus
${DB_NAME}.reference = false
${DB_NAME}.codonTable = Standard
EOCONFIG

echo "✓ SnpEff config created: ${OUTPUT_DIR}/snpeff.config"

# ============================================================================
# Build the SnpEff database
# ============================================================================

echo "Building SnpEff database..."

module load snpeff/5.2
SNPEFF_JAR="${EBROOTSNPEFF}/snpEff.jar"

cd "${OUTPUT_DIR}"

java -Xmx60g -jar "${SNPEFF_JAR}" build \
    -gff3 \
    -noCheckProtein \
    -noCheckCds \
    -v \
    -c "${OUTPUT_DIR}/snpeff.config" \
    "${DB_NAME}"
    
if [[ ! -f "${OUTPUT_DIR}/${DB_NAME}/snpEffectPredictor.bin" ]]; then
    echo "ERROR: build finished but snpEffectPredictor.bin was not created" >&2
    exit 1
fi

echo "=========================================="
echo "SnpEff Database Build Complete"
echo "Database predictor created: ${OUTPUT_DIR}/${DB_NAME}/snpEffectPredictor.bin"
echo "=========================================="

exit 0
