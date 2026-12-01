#!/bin/bash
#SBATCH --job-name=maf_to_mfa
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=maf_to_mfa_%j.log
#SBATCH --error=maf_to_mfa_%j.err
#SBATCH --account=
#SBATCH --mail-type=ALL
#SBATCH --mail-user=

set -euo pipefail

BASE_DIR="/home/paiges/scratch/Hamlets"
SCRIPT_DIR="${BASE_DIR}/scripts/PhyloP/my_PhyloP_scripts/conservation"
MAF_INPUT="${BASE_DIR}/hamlet_conservation.maf"
OUTPUT_DIR="${SCRIPT_DIR}/scaffold_mfas"
FOCAL_SPECIES="Hypoplectrus_puella"
CONVERTER="${SCRIPT_DIR}/maf_to_mfa.py"

echo "=========================================="
echo "MAF to Per-Scaffold MFA Conversion"
echo "=========================================="
echo "MAF input:    ${MAF_INPUT}"
echo "Focal species (excluded from MFA): ${FOCAL_SPECIES}"
echo "Output dir:   ${OUTPUT_DIR}"
echo "=========================================="
echo ""

# ============================================================================
# Validation
# ============================================================================

for f in "${MAF_INPUT}" "${CONVERTER}"; do
    if [[ ! -f "${f}" ]]; then
        echo "ERROR: Missing file: ${f}" >&2
        exit 1
    fi
done

echo "✓ Input files present"

mkdir -p "${OUTPUT_DIR}"

# ============================================================================
# Load Python (via the cactus environment)
# ============================================================================

module purge
module load StdEnv/2023 gcc/12.3 intel/2025.2.0 xml-libxml/2.0208 hdf5/1.14.6 flexiblas/3.4.5 blis/2.0
source "${BASE_DIR}/cactus/cactus_env/bin/activate"

echo "✓ Python available: $(command -v python3)"

# ============================================================================
# Run conversion
# ============================================================================

echo ""
echo "Running MAF -> MFA conversion..."
echo "Start time: $(date)"

python3 "${CONVERTER}" \
    --maf "${MAF_INPUT}" \
    --focal-species "${FOCAL_SPECIES}" \
    --out-dir "${OUTPUT_DIR}"

echo "End time: $(date)"

# ============================================================================
# Summary
# ============================================================================

# Scaffolds with no aligned outgroup rows used to be written as empty files;
# remove any left over from earlier runs so gerpcol never sees them
find "${OUTPUT_DIR}" -name "*_GERP_formatted.mfa" -empty -delete

N_SCAFFOLDS=$(find "${OUTPUT_DIR}" -name "*_GERP_formatted.mfa" | wc -l)

echo ""
echo "=========================================="
echo "Conversion Complete"
echo "=========================================="
echo "Scaffolds written: ${N_SCAFFOLDS}"
echo "Output directory:  ${OUTPUT_DIR}"
# `|| true`: head closing the pipe early sends ls a SIGPIPE (exit 141), which
# pipefail + set -e would otherwise turn into a job failure (it did, job 5279348)
ls -lh "${OUTPUT_DIR}" | head -10 || true
echo ""
echo "Next step: sbatch 03_fish_run_gerpcol.sh"
echo "=========================================="

exit 0