#!/bin/bash
#SBATCH --job-name=gerp_to_bed
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=gerp_to_bed_%j.log
#SBATCH --error=gerp_to_bed_%j.err
#SBATCH --account=
#SBATCH --mail-type=ALL
#SBATCH --mail-user=

# Turn the per-scaffold gerpcol output (GERP_direct/<UXGA accession>.rs_scores.tsv,
# from 03_fish_gerpcol.sh) into one bgzipped, tabix-indexed, LG-named BED for
# annotating the VCF
#
# Output columns: chrom (LG name), start (0-based), end, RS_score, NeutralRate
#
#  - Pos in the fork's output is 0-based (Taylor et al.), so start = Pos, end = Pos+1.
#  - No global sort: each scaffold file is already in ascending Pos and is written
#    as one contiguous block, which is all tabix needs. The script checks both
#    properties and fails if either is violated.
#  - Rows with RS_score exactly 1 are DROPPED. Taylor et al. state that a value of 1
#    means too many species in the alignment have missing data, i.e. a placeholder.
#    The count dropped is reported. 
#  - Scaffolds missing from accn_to_LG_map.tsv keep their UXGA name (not silently
#    dropped); how many, and how many rows, is reported.

set -euo pipefail

BASE_DIR="/home/paiges/scratch/Hamlets"
GERP_DIR="${BASE_DIR}/GERP_direct"
MAP="${BASE_DIR}/accn_to_LG_map.tsv"          # UXGA accession <TAB> LG name (Phase 0.5)
OUT="${BASE_DIR}/conservation_fish.bed.gz"
WORK_DIR="${BASE_DIR}/gerp_to_bed_work_${SLURM_JOB_ID:-manual}"

echo "=========================================="
echo "gerpcol output -> LG-named conservation BED"
echo "=========================================="
echo "Input dir:  ${GERP_DIR}"
echo "Map:        ${MAP}"
echo "Output:     ${OUT}"
echo "=========================================="

for f in "${MAP}"; do
    [[ -f "${f}" ]] || { echo "ERROR: Missing file: ${f}" >&2; exit 1; }
done
N_IN=$(find "${GERP_DIR}" -maxdepth 1 -name '*.rs_scores.tsv' | wc -l)
[[ "${N_IN}" -gt 0 ]] || { echo "ERROR: no *.rs_scores.tsv in ${GERP_DIR}" >&2; exit 1; }
echo "✓ ${N_IN} scaffold score files found"

module load StdEnv/2023 htslib

mkdir -p "${WORK_DIR}"
SUMMARY="${WORK_DIR}/summary.tsv"
AWK_FILE="${WORK_DIR}/to_bed.awk"

cat > "${AWK_FILE}" <<'AWK'
BEGIN {
  while ((getline line < mapfile) > 0) {
    split(line, a, /[ \t]+/)
    if (a[1] != "") m[a[1]] = a[2]
  }
  close(mapfile)
}
# first line of each file: work out the scaffold's LG name (or keep the UXGA accession)
FNR == 1 {
  acc = FILENAME; sub(/.*\//, "", acc); sub(/\.rs_scores\.tsv$/, "", acc)
  if (acc in m) { chrom = m[acc]; is_mapped = 1; n_mapped++ }
  else          { chrom = acc;    is_mapped = 0; n_unmapped++ }
  if ((chrom in seen) && chrom != prev_chrom) dup_blocks++
  seen[chrom] = 1; prev_chrom = chrom; prev_pos = -1
}
$1 !~ /^[0-9]+$/ { next }                 # header row (or any non-numeric line)
{
  pos = $1 + 0
  if (pos <= prev_pos) disorder++
  prev_pos = pos
  if ($3 == 1) { dropped_rs1++; next }    # RS of exactly 1 = too much missing data (Taylor et al.)
  kept++
  if (!is_mapped) rows_unmapped++
  printf "%s\t%d\t%d\t%s\t%s\n", chrom, pos, pos + 1, $3, $2
}
END {
  printf "kept\t%d\ndropped_rs1\t%d\nscaffolds_mapped\t%d\nscaffolds_unmapped\t%d\nrows_unmapped\t%d\ndisorder\t%d\ndup_blocks\t%d\n",
         kept, dropped_rs1, n_mapped, n_unmapped, rows_unmapped, disorder, dup_blocks > summary
}
AWK

echo "Converting (this streams ~one row per scored base; expect tens of minutes)..."
echo "Start time: $(date)"

awk -v mapfile="${MAP}" -v summary="${SUMMARY}" -f "${AWK_FILE}" \
    "${GERP_DIR}"/*.rs_scores.tsv | bgzip -@ 2 -c > "${OUT}.tmp.gz"

echo "End time: $(date)"
echo ""
echo "Summary:"
cat "${SUMMARY}"

DISORDER=$(awk -F'\t' '$1=="disorder"{print $2}' "${SUMMARY}")
DUPS=$(awk -F'\t' '$1=="dup_blocks"{print $2}' "${SUMMARY}")
if [[ "${DISORDER:-0}" -ne 0 || "${DUPS:-0}" -ne 0 ]]; then
    echo "ERROR: input not in ascending, contiguous order (disorder=${DISORDER}, dup_blocks=${DUPS})." >&2
    echo "tabix needs ascending positions within contiguous chromosome blocks; the" >&2
    echo "temporary output ${OUT}.tmp.gz was left in place for inspection." >&2
    exit 1
fi

mv "${OUT}.tmp.gz" "${OUT}"
tabix -f -p bed "${OUT}"

echo ""
echo "Chromosomes in the output (should be LG-style, matching the VCF):"
tabix -l "${OUT}" | sed -n '1,30p'
echo "Number of chromosomes in the output: $(tabix -l "${OUT}" | wc -l)"
echo "UXGA-named (unmapped) chromosomes left: $(tabix -l "${OUT}" | grep -c '^UXGA' || true)"
ls -lh "${OUT}" "${OUT}.tbi"

rm -rf "${WORK_DIR}"
echo "Done."
exit 0