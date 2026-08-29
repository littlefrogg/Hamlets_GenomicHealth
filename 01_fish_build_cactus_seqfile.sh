#!/bin/bash
# Build Cactus 2-leaf seqfile for hamlet + zebrafish (Danio rerio)
# Uses reference genome from 467-fish HAL alignment
# Output: cactus_fish/seqfile.txt for Cactus progressive alignment

set -euo pipefail

BASE_DIR="/home/paiges/scratch/Hamlets"
SCRIPT_DIR="${BASE_DIR}/scripts/PhyloP/my_PhyloP_scripts/conservation"
HAMLET_FASTA="${BASE_DIR}/phyps2e_all.fas"
ZEBRAFISH_REF="${SCRIPT_DIR}/danio_rerio_ref.fa"  # Will extract from HAL or external source
SEQFILE_DIR="${SCRIPT_DIR}/cactus_fish"
SEQFILE="${SEQFILE_DIR}/seqfile.txt"

mkdir -p "${SEQFILE_DIR}"

echo "=========================================="
echo "Build Cactus Seqfile: Hamlets + Zebrafish"
echo "=========================================="
echo "Hamlet reference:     ${HAMLET_FASTA}"
echo "Zebrafish reference:  ${ZEBRAFISH_REF} (if available)"
echo "Seqfile output:       ${SEQFILE}"
echo "=========================================="
echo ""

# Validate hamlet FASTA
if [[ ! -f "${HAMLET_FASTA}" ]]; then
    echo "ERROR: Hamlet FASTA not found: ${HAMLET_FASTA}" >&2
    exit 1
fi

echo "✓ Hamlet FASTA present"

# Check for zebrafish reference
if [[ -f "${ZEBRAFISH_REF}" ]]; then
    echo "✓ Zebrafish reference present (external download)"
elif [[ -f "${SCRIPT_DIR}/danio_rerio.fa" ]]; then
    ln -sf "${SCRIPT_DIR}/danio_rerio.fa" "${ZEBRAFISH_REF}"
    echo "✓ Zebrafish reference linked"
else
    echo ""
    echo "WARNING: Zebrafish reference genome not found at:"
    echo "  ${ZEBRAFISH_REF}"
    echo ""
    echo "Options to proceed:"
    echo "  1. Download Danio rerio reference (e.g., GRCz11 from NCBI)"
    echo "  2. Place at: ${ZEBRAFISH_REF}"
    echo "  3. Re-run this script"
    echo ""
    echo "For now, creating seqfile template for manual completion..."
fi

# Create seqfile in Progressive Cactus format:
#   1) Newick tree
#   2+) name/path lines for each leaf
cat > "${SEQFILE}" <<EOF
(Phyps2eWhole:1.0,DanioRerio:1.0);
Phyps2eWhole ${HAMLET_FASTA}
DanioRerio ${ZEBRAFISH_REF}
EOF

# Create human-readable version with paths
cat > "${SEQFILE_DIR}/seqfile_with_paths.txt" <<EOF
# Cactus 2-leaf seqfile for hamlets + zebrafish
# Format: Name Path
# Tree format: (Hamlets, Zebrafish);

# Tree (simple 2-leaf, equal branch lengths for now):
(Phyps2eWhole:1.0,DanioRerio:1.0);
Phyps2eWhole ${HAMLET_FASTA}
DanioRerio ${ZEBRAFISH_REF}
EOF

echo ""
echo "Seqfile created:"
cat "${SEQFILE}"
echo ""
echo "Full seqfile with paths:"
cat "${SEQFILE_DIR}/seqfile_with_paths.txt"
echo ""
echo "=========================================="
echo "✓ Seqfile Ready"
echo "=========================================="
echo ""
echo "If zebrafish reference not yet available:"
echo "  Download: wget ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/002/035/GCF_000002035.6_GRCz11/GCF_000002035.6_GRCz11_genomic.fna.gz"
echo "  Place at: ${ZEBRAFISH_REF}"
echo ""
echo "Next step: sbatch 02_fish_run_cactus.sh"
echo "=========================================="
