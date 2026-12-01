#!/bin/bash
#SBATCH --job-name=extract_ancestral
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=extract_ancestral_%j.log
#SBATCH --error=extract_ancestral_%j.err
#SBATCH --account=
#SBATCH --mail-type=ALL
#SBATCH --mail-user=

# Extract ancestral alleles for Hypoplectrus_puella directly from the
# 467-fish HAL
#
# Restricted to variant positions in phyps2e_all.snpeff.vcf.gz 
# rather than the whole genome lifting over all 612 Mb is unnecessary
#
# Coordinate handling: Hypoplectrus_puella's sequences in the HAL use NCBI
# accession names (UXGA010000NN.1), but the VCF uses LG01-style names. This
# script converts LG -> UXGA before querying the HAL (via accn_to_LG_map.tsv,
# built in EXECUTION_GUIDE.md Phase 0.5), and carries the ORIGINAL LG-named
# position through halLiftover's BED "name" field — so the final output is
# already LG-named with no separate rename-after-the-fact step needed.
#
# Output: ancestral_alleles_fish.bed.gz (BED4: LG_chrom, start, end, ancestral_allele)

set -euo pipefail

BASE_DIR="/home/paiges/scratch/Hamlets"
SCRIPT_DIR="${BASE_DIR}/scripts/PhyloP/my_PhyloP_scripts/conservation"
HAL_467="${SCRIPT_DIR}/467-bony-fish.hal"
HAMLET_GENOME="Hypoplectrus_puella"          # name of the leaf INSIDE the HAL
ANCESTOR_NODE="Fish10K_Anc_138"              
VCF_INPUT="${BASE_DIR}/phyps2e_all.snpeff.vcf.gz"   
ACCN_MAP="${BASE_DIR}/accn_to_LG_map.tsv"    
OUTPUT_BED="${BASE_DIR}/ancestral_alleles_fish.bed.gz"
WORK_DIR="${SCRIPT_DIR}/ancestral_direct/work_${SLURM_JOB_ID}"
CACTUS_HOME="${BASE_DIR}/cactus"

echo "=========================================="
echo "Extract Ancestral Alleles (467-Fish HAL, direct)"
echo "=========================================="
echo "HAL:             ${HAL_467}"
echo "Hamlet genome:    ${HAMLET_GENOME}"
echo "Ancestor node:    ${ANCESTOR_NODE}"
echo "VCF input:        ${VCF_INPUT}"
echo "Accession map:    ${ACCN_MAP}"
echo "Output BED:        ${OUTPUT_BED}"
echo "Work directory:    ${WORK_DIR}"
echo "=========================================="
echo ""

# ============================================================================
# Validation
# ============================================================================

for f in "${HAL_467}" "${VCF_INPUT}" "${ACCN_MAP}"; do
    if [[ ! -f "${f}" ]]; then
        echo "ERROR: Missing file: ${f}" >&2
        exit 1
    fi
done

echo "✓ All input files present"

mkdir -p "${WORK_DIR}"
cd "${WORK_DIR}"

# ============================================================================
# Load tools
# ============================================================================

module purge
module load StdEnv/2023 gcc/12.3 intel/2025.2.0 xml-libxml/2.0208 hdf5/1.14.6 flexiblas/3.4.5 blis/2.0
module load samtools htslib bedtools bcftools
source "${CACTUS_HOME}/cactus_env/bin/activate"
export PATH="${CACTUS_HOME}/bin:${PATH}"

# ============================================================================
# Stage 1: Get VCF variant positions, in LG-named coordinates
# ============================================================================

echo "Stage 1: Extracting variant positions from VCF..."

bcftools query -f '%CHROM\t%POS\n' "${VCF_INPUT}" | \
    awk 'BEGIN{OFS="\t"} {print $1, $2-1, $2, $1"_"$2, 0, "+"}' \
    > "${WORK_DIR}/hamlet_variant_positions.LGnamed.bed6"

N_VARIANTS=$(wc -l < "${WORK_DIR}/hamlet_variant_positions.LGnamed.bed6")
echo "  Found ${N_VARIANTS} variant positions"

if [[ "${N_VARIANTS}" -eq 0 ]]; then
    echo "ERROR: No variant positions extracted from VCF. Check VCF path/format." >&2
    exit 1
fi

# ============================================================================
# Stage 2: Convert LG-named positions to UXGA accession names for HAL query
# ============================================================================

echo "Stage 2: Converting LG names to UXGA accessions for HAL lookup..."

# Build reverse map (LG -> UXGA) from the existing UXGA -> LG map
awk -F'\t' 'BEGIN{OFS="\t"} {print $2, $1}' "${ACCN_MAP}" > "${WORK_DIR}/LG_to_accn_map.tsv"

# Join: replace column 1 (LG name) with its UXGA accession, keep original
# LG-named position in the name field (column 4) for later reconstruction
awk -F'\t' '
  NR==FNR { map[$1]=$2; next }
  { if ($1 in map) print map[$1], $2, $3, $4, $5, $6; else missing++ }
  END { if (missing > 0) print "WARNING: " missing " positions had no UXGA mapping (chromosome not in map)" > "/dev/stderr" }
' OFS='\t' "${WORK_DIR}/LG_to_accn_map.tsv" "${WORK_DIR}/hamlet_variant_positions.LGnamed.bed6" \
    > "${WORK_DIR}/hamlet_variant_positions.UXGAnamed.bed6"

N_MAPPED=$(wc -l < "${WORK_DIR}/hamlet_variant_positions.UXGAnamed.bed6")
echo "  ${N_MAPPED}/${N_VARIANTS} positions successfully mapped to UXGA accessions"

if [[ "${N_MAPPED}" -eq 0 ]]; then
    echo "ERROR: Zero positions mapped to UXGA accessions — check accn_to_LG_map.tsv" >&2
    exit 1
fi

# ============================================================================
# Stage 3: Liftover hamlet (UXGA-named) positions to ancestor coordinates
# ============================================================================

echo "Stage 3: Running halLiftover to ancestor node ${ANCESTOR_NODE}..."

halLiftover "${HAL_467}" "${HAMLET_GENOME}" "${WORK_DIR}/hamlet_variant_positions.UXGAnamed.bed6" \
    "${ANCESTOR_NODE}" "${WORK_DIR}/ancestor_positions.bed6"

# A hamlet position can lift to more than one ancestor locus (paralogy). Those
# have no single defensible ancestral base, so keep only uniquely mapped sites.
awk -F'\t' 'NR==FNR{c[$4]++; next} c[$4]==1' \
    "${WORK_DIR}/ancestor_positions.bed6" "${WORK_DIR}/ancestor_positions.bed6" \
    > "${WORK_DIR}/ancestor_positions.unique.bed6"

N_RAW_LIFTED=$(wc -l < "${WORK_DIR}/ancestor_positions.bed6")
N_LIFTED=$(wc -l < "${WORK_DIR}/ancestor_positions.unique.bed6")
echo "  ${N_RAW_LIFTED} lifted intervals; ${N_LIFTED} uniquely mapped positions kept"
echo "  ${N_LIFTED}/${N_MAPPED} positions successfully lifted to ${ANCESTOR_NODE}"
echo "  (positions with no output here fall in alignment gaps — expected, not an error)"

if [[ "${N_LIFTED}" -eq 0 ]]; then
    echo "ERROR: Zero positions lifted over. Check ANCESTOR_NODE name and HAL structure." >&2
    exit 1
fi

# ============================================================================
# Stage 4: Extract ancestor's reconstructed sequence
# ============================================================================

echo "Stage 4: Extracting ${ANCESTOR_NODE} reconstructed sequence..."

hal2fasta "${HAL_467}" "${ANCESTOR_NODE}" > "${WORK_DIR}/${ANCESTOR_NODE}.fa"
samtools faidx "${WORK_DIR}/${ANCESTOR_NODE}.fa"

echo "  ✓ Ancestor FASTA extracted and indexed"

# ============================================================================
# Stage 5: Pull ancestral base at each lifted position, keyed by original
# LG-named hamlet position (carried through in the name field)
# ============================================================================

echo "Stage 5: Fetching ancestral bases..."

# bedtools getfasta -name -tab: outputs "name<TAB>sequence" per line,
# preserving the name field (our original LG_chrom_pos identifier) rather
# than the ancestor's own coordinates — this is what lets us skip a
# separate rename-back step.
# -s: if the hamlet segment is inverted relative to the ancestor, halLiftover
# reports "-" in column 6 and the ancestral base must be reverse-complemented.
bedtools getfasta -fi "${WORK_DIR}/${ANCESTOR_NODE}.fa" -bed "${WORK_DIR}/ancestor_positions.unique.bed6" \
    -name -s -tab > "${WORK_DIR}/ancestral_bases.tsv"

# Reconstruct final BED4 (LG_chrom, start, end, ancestral_allele) from the
# name field (format: LGchrom_pos, e.g. "LG01_123456") + fetched base.
# bedtools getfasta appends a suffix like "::LG01_123456" if -name produces
# duplicate-safe labels; strip any such suffix before parsing.
awk -F'\t' 'BEGIN{OFS="\t"}
{
    name = $1
    sub(/::.*/, "", name)          # strip any bedtools-added coordinate suffix
    sub(/\([+-]\)$/, "", name)     # older bedtools: name(+) / name(-)
    n = split(name, parts, "_")
    pos = parts[n]
    chrom = name
    sub(/_[0-9]+$/, "", chrom)
    base = toupper($2)
    print chrom, pos-1, pos, base
}' "${WORK_DIR}/ancestral_bases.tsv" | sort -k1,1 -k2,2n > "${WORK_DIR}/ancestral_alleles_fish.bed"

N_OUTPUT=$(wc -l < "${WORK_DIR}/ancestral_alleles_fish.bed")
echo "  ${N_OUTPUT} ancestral allele calls written"

# ============================================================================
# Stage 6: Compress and index
# ============================================================================

echo "Stage 6: Compressing and indexing..."

bgzip -f "${WORK_DIR}/ancestral_alleles_fish.bed"
tabix -p bed "${WORK_DIR}/ancestral_alleles_fish.bed.gz"

mv "${WORK_DIR}/ancestral_alleles_fish.bed.gz"* "${BASE_DIR}/"

# ============================================================================
# QC: confirm output chromosome names match the VCF (LG-style, not UXGA)
# ============================================================================

echo ""
echo "QC: output chromosome names (should be LG-style, matching your VCF):"
zcat "${OUTPUT_BED}" | cut -f1 | sort -u | head -10

# ============================================================================
# Summary
# ============================================================================

echo ""
echo "=========================================="
echo "Ancestral Alleles Extraction Complete"
echo "=========================================="
echo "Output:   ${OUTPUT_BED}"
echo "Index:    ${OUTPUT_BED}.tbi"
echo ""
echo "Coverage: ${N_OUTPUT}/${N_VARIANTS} VCF variant positions got an"
echo "ancestral allele call (${N_VARIANTS} total, ${N_MAPPED} mapped to"
echo "UXGA accessions, ${N_LIFTED} successfully lifted to ${ANCESTOR_NODE})."
ls -lh "${OUTPUT_BED}"* 2>/dev/null || echo "Output files ready"
echo "=========================================="

# Cleanup
rm -rf "${WORK_DIR}"

exit 0