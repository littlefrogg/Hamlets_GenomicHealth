#!/bin/bash

################################################################################
#
#  STAR Multi-Reference RS Aggregation
#  Collects and summarizes RS scores across all 9 reference species
#
#  Produces: 
#    - Per-species mean RS by reference (genetic load comparison matrix)
#    - Per-species median RS across all references (consensus genetic load)
#
#  Usage: bash run_star_aggregate_rs.sh
#
################################################################################

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_star_multiref_config.sh"

echo "[$(date)] STAR Multi-Reference RS Aggregation Starting"
echo ""

GERP_AGG_DIR="${STAR_OUT_BASE}/05_GERP_RS_multiref"
OUTPUT_DIR="${STAR_OUT_BASE}/08_RS_Analysis"
mkdir -p "$OUTPUT_DIR"

# Reference to normal RS interpretation: neutral = ~0.187, constrained >0.5, accelerated <0
echo "[$(date)] Creating aggregation tables..."
echo ""

################################################################################
#  Collect mean RS per species per reference
################################################################################

# Create header: species | rs_to_pue | rs_to_uni | rs_to_ind | ... | mean_rs_all_refs

SUMMARY_FILE="${OUTPUT_DIR}/species_genetic_load_by_reference.tsv"
> "$SUMMARY_FILE"

# Write header
HEADER="species"
for ref_spec in "${REFERENCE_SPECIES[@]}"; do
  IFS=':' read -r REF_CODE REF_NAME <<< "$ref_spec"
  HEADER="${HEADER}	mean_rs_to_${REF_CODE}"
done
HEADER="${HEADER}	median_rs_across_refs	mean_rs_across_refs"
echo "$HEADER" >> "$SUMMARY_FILE"

################################################################################
#  For each query species, compute mean RS from each reference
################################################################################

for query_spec in "${QUERY_SPECIES[@]}"; do
  IFS=':' read -r QUERY_CODE QUERY_NAME <<< "$query_spec"
  
  LINE="$QUERY_CODE"
  RS_VALUES=()
  
  # For each reference, find the RS score for this query species
  for ref_spec in "${REFERENCE_SPECIES[@]}"; do
    IFS=':' read -r REF_CODE REF_NAME <<< "$ref_spec"
    
    REF_GERP_DIR="${GERP_AGG_DIR}/gerp_${REF_CODE}_ref"
    
    # Find all rs_scores.tsv files for this query species in this reference
    # Extract RS scores and compute mean
    MEAN_RS="NA"
    
    if [ -d "$REF_GERP_DIR" ]; then
      # Collect RS scores from all scaffolds for this query species
      RS_SCORES=$(find "$REF_GERP_DIR" -name "Scaffold*.rs_scores.tsv" -type f \
        -exec grep "^[^#]" {} \; 2>/dev/null | awk '{print $NF}' | sort -n)
      
      if [ ! -z "$RS_SCORES" ]; then
        # Compute mean using awk
        MEAN_RS=$(echo "$RS_SCORES" | awk '{sum+=$1; n++} END {if(n>0) printf "%.6f", sum/n; else print "NA"}')
        RS_VALUES+=("$MEAN_RS")
      fi
    fi
    
    LINE="${LINE}	${MEAN_RS}"
  done
  
  # Compute median and mean across all references
  if [ ${#RS_VALUES[@]} -gt 0 ]; then
    # Filter out NA values and compute stats
    VALID_RS=$(printf '%s\n' "${RS_VALUES[@]}" | grep -v "^NA$" | sort -n)
    
    if [ ! -z "$VALID_RS" ]; then
      # Median
      MEDIAN=$(echo "$VALID_RS" | \
        awk '{a[NR]=$1} END {if(NR%2==1) print a[(NR+1)/2]; else print (a[NR/2]+a[NR/2+1])/2}')
      
      # Mean
      OVERALL_MEAN=$(echo "$VALID_RS" | \
        awk '{sum+=$1; n++} END {if(n>0) printf "%.6f", sum/n; else print "NA"}')
      
      LINE="${LINE}	${MEDIAN}	${OVERALL_MEAN}"
    else
      LINE="${LINE}	NA	NA"
    fi
  else
    LINE="${LINE}	NA	NA"
  fi
  
  echo "$LINE" >> "$SUMMARY_FILE"
done

echo "[$(date)] Complete aggregation table written to:"
echo "  $SUMMARY_FILE"
echo ""
echo "Table interpretation:"
echo "  - Each row = one query species"
echo "  - Columns: mean_rs_to_X = mean RS when species X is reference"
echo "  - median_rs_across_refs = species' genetic load (consensus across all refs)"
echo "  - mean_rs_across_refs = species' mean genetic load (consensus across all refs)"
echo ""
echo "Higher mean RS = higher genetic load (more deleterious mutations)"
echo "Lower mean RS = lower genetic load (fewer deleterious mutations)"
echo ""

################################################################################
#  Create ranked list of species by genetic load
################################################################################

RANKED_FILE="${OUTPUT_DIR}/species_ranked_by_genetic_load.tsv"
echo "species	median_rs	rank" > "$RANKED_FILE"

tail -n+2 "$SUMMARY_FILE" | \
  awk -F'\t' '{
    n=NF-1  # second-to-last column
    print $1, $n
  }' | \
  grep -v "^species" | \
  sort -k2 -rn | \
  awk '{print $1, $2, NR}' >> "$RANKED_FILE"

echo "[$(date)] Ranked list written to:"
echo "  $RANKED_FILE"
echo ""
cat "$RANKED_FILE"
echo ""

echo "[$(date)] RS Aggregation complete!"
echo ""
echo "Summary files in: $OUTPUT_DIR"
echo "  - species_genetic_load_by_reference.tsv (detailed table)"
echo "  - species_ranked_by_genetic_load.tsv (ranked by load)"
echo ""
