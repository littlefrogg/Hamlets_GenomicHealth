#!/bin/bash
#SBATCH --job-name=fish_hal2maf_export
#SBATCH --time=60:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=fish_hal2maf_export_%j.log
#SBATCH --error=fish_hal2maf_export_%j.err
#SBATCH --account=
#SBATCH --mail-type=ALL
#SBATCH --mail-user=

set -euo pipefail

BASE_DIR="/home/paiges/scratch/Hamlets"
SCRIPT_DIR="${BASE_DIR}/scripts/PhyloP/my_PhyloP_scripts/conservation"
HAL_467="${SCRIPT_DIR}/467-bony-fish.hal"
OUTPUT_MAF="${BASE_DIR}/hamlet_conservation.maf"
WORK_DIR="${SCRIPT_DIR}/ancestral_direct/work_haltomaf_${SLURM_JOB_ID}"
CACTUS_HOME="${BASE_DIR}/cactus"

TARGET_GENOMES="Hypoplectrus_puella,Serranus_cabrilla,Plectropomus_leopardus,Epinephelus_akaara,Epinephelus_lanceolatus,Epinephelus_coioides,Epinephelus_fuscoguttatus,Chromileptes_altivelis,Cephalopholis_sonnerati,Lethrinus_olivaceus"

echo "=========================================="
echo "hal2maf Export for Conservation Scoring"
echo "=========================================="
echo "HAL:             ${HAL_467}"
echo "Reference genome: Hypoplectrus_puella"
echo "Target genomes:   ${TARGET_GENOMES}"
echo "Output MAF:        ${OUTPUT_MAF}"
echo "Work directory:    ${WORK_DIR}"
echo "=========================================="
echo ""

# ============================================================================
# Validation
# ============================================================================

if [[ ! -f "${HAL_467}" ]]; then
    echo "ERROR: Missing file: ${HAL_467}" >&2
    exit 1
fi

echo "✓ HAL file present"

mkdir -p "${WORK_DIR}"
cd "${WORK_DIR}"

# ============================================================================
# Load tools 
# ============================================================================

module purge
module load StdEnv/2023 gcc/12.3 intel/2025.2.0 xml-libxml/2.0208 hdf5/1.14.6 flexiblas/3.4.5 blis/2.0
source "${CACTUS_HOME}/cactus_env/bin/activate"
export PATH="${CACTUS_HOME}/bin:${PATH}"

if ! command -v hal2maf &>/dev/null; then
    echo "ERROR: hal2maf not found on PATH after loading modules/environment" >&2
    exit 1
fi

echo "✓ hal2maf available: $(command -v hal2maf)"

# ============================================================================
# Run hal2maf
# ============================================================================

echo ""
echo "Running hal2maf (this may take a while for a 10-genome export —"
echo "confirmed ~39.5h for this exact target list on 2026-09-24/26)..."
echo "Start time: $(date)"

hal2maf "${HAL_467}" "${WORK_DIR}/hamlet_conservation.maf" \
    --refGenome Hypoplectrus_puella \
    --targetGenomes "${TARGET_GENOMES}" \
    --noAncestors

echo "End time: $(date)"

if [[ ! -f "${WORK_DIR}/hamlet_conservation.maf" ]] || [[ ! -s "${WORK_DIR}/hamlet_conservation.maf" ]]; then
    echo "ERROR: hal2maf did not produce a non-empty MAF file" >&2
    exit 1
fi

# ============================================================================
# Move output to persistent storage BEFORE any further processing 
# ==========================================

mv "${WORK_DIR}/hamlet_conservation.maf" "${OUTPUT_MAF}"
echo "✓ Output moved to persistent storage: ${OUTPUT_MAF}"

# ============================================================================
# Sanity checks 
# ============================================================================

# hal2maf emits bare "a" (no trailing space) when there's
# no per-block score
N_BLOCKS=$(grep -cE '^a($| )' "${OUTPUT_MAF}" || echo 0)
echo "✓ MAF contains ${N_BLOCKS} alignment blocks"

echo ""
echo "Genomes present in output MAF:"
grep '^s ' "${OUTPUT_MAF}" | awk '{print $2}' | sed 's/\..*//' | sort -u || true

# ============================================================================
# Summary
# ============================================================================

echo ""
echo "=========================================="
echo "hal2maf Export Complete"
echo "=========================================="
echo "Output: ${OUTPUT_MAF}"
ls -lh "${OUTPUT_MAF}"
echo ""
echo "Next step: run gerpcol/phyloP on this MAF (see STAR_MULTIREF_README.md's"
echo "Phase 2 for the gerpcol command shape, now applied to this real,"
echo "deep-clade alignment instead of the shelved within-radiation one)."
echo "=========================================="

# Cleanup work directory (the MAF itself has already been moved out)
rm -rf "${WORK_DIR}"

exit 0
