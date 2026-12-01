#!/bin/bash
#SBATCH --job-name=snpeff_db_build
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=80G
#SBATCH --output=snpeff_db_build_%j.log
#SBATCH --error=snpeff_db_build_%j.err
#SBATCH --account=
#SBATCH --mail-type=ALL
#SBATCH --mail-user=

# Build a custom SnpEff database for hamlets from HP.annotation.named.gff
# Adapted from eric's build_snpeff_db.nf
# Input: Reference FASTA + annotation GFF
# Output: snpeff_data/ directory + snpeff.config

set -euo pipefail

# ============================================================================
# Configuration
# ============================================================================

BASE_DIR="/home/paiges/scratch/Hamlets"
FASTA="${BASE_DIR}/Hpue_genome_unmasked_01.fna"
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
    echo "This will fail at the very end of 'snpEff build' with:" >&2
    echo "  FATAL ERROR: Most Exons do not have sequences!" >&2
    echo "Do not proceed — verify FASTA and GFF are from the same assembly" >&2
    echo "and use matching sequence names before re-running." >&2
    exit 1
fi

if [[ "${OVERLAP_COUNT}" -lt "${GFF_COUNT}" ]]; then
    echo "WARNING: Only ${OVERLAP_COUNT}/${GFF_COUNT} GFF chromosomes have a" >&2
    echo "matching FASTA sequence. Some genes will fail to get sequence data." >&2
    echo "Continuing, but check output carefully." >&2
fi

echo "✓ Chromosome names overlap sufficiently to proceed"

# ============================================================================
# Setup directories
# ============================================================================

mkdir -p "${OUTPUT_DIR}/${DB_NAME}"
mkdir -p "${OUTPUT_DIR}/genomes"

echo "✓ Created output directories"

# ============================================================================
# Copy reference sequences
# ============================================================================

echo "Copying reference sequences..."
cp "${FASTA}" "${OUTPUT_DIR}/genomes/${DB_NAME}.fa"
cp "${FASTA}" "${OUTPUT_DIR}/${DB_NAME}/sequences.fa"
echo "✓ Reference sequences copied"

# ============================================================================
# Preprocess GTF: normalize transcript IDs
# ============================================================================

# SnpEff requires transcript_id to match between GTF and CDS/protein FASTs
# (which we don't have for hamlets). In GTF-only mode, we normalize
# transcript_id to be locus_tag + "_" + protein_id (or just locus_tag if no protein_id).
# if IDs are already normalized, no change.

echo "Preprocessing GFF/GTF annotation..."

cat > /tmp/normalize_gtf.awk <<'EOF'
BEGIN {
    OFS = "\t"
}
{
    if ($3 == "CDS" || $3 == "exon" || $3 == "gene" || $3 == "mRNA") {
        # Extract locus_tag and protein_id from column 9 (attributes)
        loc_tag = ""
        prot_id = ""
        
        # Parse attributes: look for locus_tag="..." and protein_id="..."
        if (match($9, /locus_tag "?[^";]*"?/)) {
            attr = substr($9, RSTART, RLENGTH)
            gsub(/locus_tag |"/, "", attr)
            loc_tag = attr
        }
        if (match($9, /protein_id "?[^";]*"?/)) {
            attr = substr($9, RSTART, RLENGTH)
            gsub(/protein_id |"/, "", attr)
            prot_id = attr
        }
        
        # Normalize transcript_id
        if (loc_tag != "" && prot_id != "") {
            new_tid = loc_tag "_" prot_id
        } else if (loc_tag != "") {
            new_tid = loc_tag
        } else {
            new_tid = ""
        }
        
        # Replace or add transcript_id in column 9
        if (new_tid != "") {
            if ($9 ~ /transcript_id/) {
                gsub(/transcript_id "[^"]*"/, "transcript_id \"" new_tid "\"", $9)
            } else {
                $9 = $9 "; transcript_id \"" new_tid "\""
            }
        }
    }
    print
}
EOF

awk -F'\t' -f /tmp/normalize_gtf.awk "${GFF}" > "${OUTPUT_DIR}/${DB_NAME}/genes.gtf"

echo "✓ GTF preprocessing complete"
echo "  Total lines:     $(wc -l < ${OUTPUT_DIR}/${DB_NAME}/genes.gtf)"
echo "  CDS features:    $(grep -c '^[^#].*CDS' ${OUTPUT_DIR}/${DB_NAME}/genes.gtf || echo 0)"
echo "  mRNA features:   $(grep -c '^[^#].*mRNA' ${OUTPUT_DIR}/${DB_NAME}/genes.gtf || echo 0)"
echo "  Gene features:   $(grep -c '^[^#].*gene' ${OUTPUT_DIR}/${DB_NAME}/genes.gtf || echo 0)"

# ============================================================================
# Create SnpEff config
# ============================================================================

echo "Creating SnpEff config..."

cat > "${OUTPUT_DIR}/snpeff.config" <<EOCONFIG
# SnpEff configuration for Hypoplectrus custom database
# Adapted for GTF-only mode (no CDS/protein FASTs)

data.dir = ./snpeff_data

# Databases (comma separated)
databases = ${DB_NAME}

# ${DB_NAME}: Hypoplectrus species, GTF-based annotation
${DB_NAME}.genome = Hypoplectrus
${DB_NAME}.reference = false
${DB_NAME}.codonTable = Standard

# Fish reference genomes
danRer11.genome = Danio rerio (Zebrafish)
danRer11.reference = true

oryLat2.genome = Oryzias latipes (Medaka)
oryLat2.reference = true

EOCONFIG

echo "✓ SnpEff config created: ${OUTPUT_DIR}/snpeff.config"

# ============================================================================
# Build the SnpEff database
# ============================================================================

echo "Building SnpEff database (this can take a while for large genomes)..."
echo "Note: -noCheckCds/-noCheckProtein used because this is a GTF-only build"
echo "with no CDS/protein FASTA (not available for this annotation) — without"
echo "these flags, the build itself succeeds but the post-build verification"
echo "step fails looking for cds.fa/protein.fa that were never meant to exist."

module load snpeff/5.2
SNPEFF_JAR="${EBROOTSNPEFF}/snpEff.jar"

cd "${OUTPUT_DIR}"   # snpeff.config uses a relative data.dir, so run from here

java -Xmx60g -jar "${SNPEFF_JAR}" build \
    -gtf22 \
    -v \
    -noCheckCds \
    -noCheckProtein \
    -c "${OUTPUT_DIR}/snpeff.config" \
    -dataDir "${OUTPUT_DIR}" \
    "${DB_NAME}"

if [[ ! -f "${OUTPUT_DIR}/${DB_NAME}/snpEffectPredictor.bin" ]]; then
    echo "ERROR: build finished but snpEffectPredictor.bin was not created" >&2
    exit 1
fi

echo "✓ SnpEff database built: ${OUTPUT_DIR}/${DB_NAME}/snpEffectPredictor.bin"

# ============================================================================
# Summary
# ============================================================================

echo ""
echo "=========================================="
echo "SnpEff Database Build Complete"
echo "=========================================="
echo "Database directory: ${OUTPUT_DIR}/${DB_NAME}/"
echo "  - sequences.fa"
echo "  - genes.gtf"
echo "Config file: ${OUTPUT_DIR}/snpeff.config"
echo ""
echo "Next step: Run Phase 3 (SnpEff annotation)"
echo "Command: sbatch 03_annotate_snpeff.sh"
echo "=========================================="

exit 0