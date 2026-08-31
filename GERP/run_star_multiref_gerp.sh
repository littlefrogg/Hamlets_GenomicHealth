#!/bin/bash

################################################################################
#
#  STAR Multi-Reference GERP Runner
#  Runs gerpcol on MFA outputs from each reference-specific STAR run
#
#  Usage: bash run_star_multiref_gerp.sh
#
#  Expected to run AFTER all 9 STAR alignment jobs complete
#
################################################################################

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_star_multiref_config.sh"

echo "[$(date)] STAR Multi-Reference GERP Runner Starting"
echo "  Results base: $STAR_RESULTS_DIR"
echo ""

# Verify GERP binary
if [ ! -x "$GERP_BIN" ]; then
  echo "ERROR: GERP binary not found or not executable: $GERP_BIN"
  exit 1
fi

# Create aggregated output directory
GERP_AGG_DIR="${STAR_OUT_BASE}/05_GERP_RS_multiref"
mkdir -p "$GERP_AGG_DIR"

################################################################################
#  Loop over reference species and run gerpcol
################################################################################

for ref_spec in "${REFERENCE_SPECIES[@]}"; do
  IFS=':' read -r REF_CODE REF_NAME <<< "$ref_spec"
  
  REF_RESULT_DIR="${STAR_RESULTS_DIR}/STAR_${REF_CODE}_ref"
  REF_GERP_DIR="${GERP_AGG_DIR}/gerp_${REF_CODE}_ref"
  
  echo "[$(date)] Processing GERP for reference: $REF_NAME (code: $REF_CODE)"
  
  if [ ! -d "$REF_RESULT_DIR" ]; then
    echo "  WARNING: Result directory not found: $REF_RESULT_DIR (skipping)"
    continue
  fi
  
  mkdir -p "$REF_GERP_DIR"
  
  # Count MFA files
  MFA_COUNT=$(find "$REF_RESULT_DIR" -name "Scaffold*_GERP_formatted.mfa" | wc -l)
  echo "  Found $MFA_COUNT MFA files in $REF_RESULT_DIR"
  
  if [ "$MFA_COUNT" -eq 0 ]; then
    echo "  WARNING: No MFA files found (alignment may have failed)"
    continue
  fi
  
  # Loop over each scaffold and run gerpcol
  for mfa_file in "$REF_RESULT_DIR"/Scaffold*_GERP_formatted.mfa; do
    basename=$(basename "$mfa_file" "_GERP_formatted.mfa")
    
    echo "  Running gerpcol on $basename..."
    
    # Run gerpcol
    # Note: GERP_REFERENCE_SPECIES should be set to REF_NAME for each run
    # but gerpcol uses the tree branch names, not control file names
    # So we use the tree-label name directly here
    "$GERP_BIN" \
      -t "$TREE_FILE" \
      -s "$GERP_SUB_RATE" \
      -f "$mfa_file" \
      -a \
      -e "$REF_NAME" \
      -v \
      -r "$GERP_RANDOM_SEED" \
      -o "${REF_GERP_DIR}/${basename}" \
      2>&1 | tee "${REF_GERP_DIR}/${basename}.log"
    
    # Convert .rates to .rs_scores.tsv (for consistency with existing pipeline)
    if [ -f "${REF_GERP_DIR}/${basename}.rates" ]; then
      mv "${REF_GERP_DIR}/${basename}.rates" "${REF_GERP_DIR}/${basename}.rs_scores.tsv"
    fi
  done
  
  echo "  GERP processing complete for reference $REF_CODE"
  echo ""
done

echo "[$(date)] All GERP runs complete!"
echo ""
echo "GERP output directories:"
find "$GERP_AGG_DIR" -mindepth 1 -maxdepth 1 -type d | sort
echo ""
echo "Next steps:"
echo "  1. Aggregate RS scores across all 9 references: bash run_star_aggregate_rs.sh"
echo "  2. Analyze genetic load per species"
echo ""
