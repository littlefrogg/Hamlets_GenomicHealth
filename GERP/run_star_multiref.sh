#!/bin/bash

################################################################################
#
#  STAR Multi-Reference Orchestrator
#  For each reference species, submit:
#    1. one reference indexing job
#    2. nine query-specific alignment jobs in parallel
#    3. one assembly job that builds per-scaffold MFAs
#
################################################################################

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_star_multiref_config.sh"

echo "[$(date)] STAR Multi-Reference Protocol Orchestration Starting"
echo "  Project base: $PROJECT_BASE"
echo "  Output base: $STAR_OUT_BASE"
echo ""

mkdir -p "$STAR_WORK_DIR" "$STAR_RESULTS_DIR" "$STAR_LOGS_DIR"

SUBMITTED_JOBS=()

for ref_spec in "${REFERENCE_SPECIES[@]}"; do
  IFS=':' read -r REF_CODE REF_NAME <<< "$ref_spec"

  echo "[$(date)] Preparing STAR run with reference: $REF_NAME (code: $REF_CODE)"

  REF_WORK_DIR="${STAR_WORK_DIR}/STAR_${REF_CODE}_ref"
  REF_RESULT_DIR="${STAR_RESULTS_DIR}/STAR_${REF_CODE}_ref"
  rm -rf "$REF_WORK_DIR" "$REF_RESULT_DIR"
  mkdir -p "$REF_WORK_DIR" "$REF_RESULT_DIR"

  REF_FASTA="${SPECIES_FASTA_DIR}/${REF_CODE}.fas"
  if [ ! -f "$REF_FASTA" ]; then
    echo "ERROR: Reference FASTA not found: $REF_FASTA"
    exit 1
  fi
  cp "$REF_FASTA" "${REF_WORK_DIR}/reference.fas"

  CONTROL_FILE="${REF_WORK_DIR}/Control_queries.tsv"
  : > "$CONTROL_FILE"
  for query_spec in "${QUERY_SPECIES[@]}"; do
    IFS=':' read -r QUERY_CODE QUERY_NAME <<< "$query_spec"
    QUERY_FASTA="${SPECIES_FASTA_DIR}/${QUERY_CODE}.fas"
    if [ ! -f "$QUERY_FASTA" ]; then
      echo "ERROR: Query FASTA not found: $QUERY_FASTA"
      exit 1
    fi
    printf '%s\t%s\n' "$QUERY_FASTA" "$QUERY_NAME" >> "$CONTROL_FILE"
  done
  echo "  Created control file: $CONTROL_FILE (9 query species)"

  INDEX_SCRIPT="${REF_WORK_DIR}/run_star_${REF_CODE}_index.slurm"
  cat > "$INDEX_SCRIPT" << 'SLURM_EOF'
#!/bin/bash
#SBATCH --job-name=STAR_ref_%REF_CODE%_index
#SBATCH --account=%ACCOUNT%
#SBATCH --time=%TIME_INDEX%
#SBATCH --cpus-per-task=1
#SBATCH --mem=%MEM_INDEX%
#SBATCH --output=%LOGS_DIR%/STAR_%REF_CODE%_index.out
#SBATCH --error=%LOGS_DIR%/STAR_%REF_CODE%_index.err
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=%EMAIL%

set -euo pipefail
cd %WORK_DIR%

module load %MODULE_STACK%
module load %BWA_MODULE%

echo "[$(date)] Indexing reference FASTA for %REF_NAME% in $PWD"
bwa index reference.fas
echo "[$(date)] Reference indexing complete for %REF_NAME%"
SLURM_EOF

  sed -i "s|%REF_CODE%|${REF_CODE}|g" "$INDEX_SCRIPT"
  sed -i "s|%REF_NAME%|${REF_NAME}|g" "$INDEX_SCRIPT"
  sed -i "s|%WORK_DIR%|${REF_WORK_DIR}|g" "$INDEX_SCRIPT"
  sed -i "s|%LOGS_DIR%|${STAR_LOGS_DIR}|g" "$INDEX_SCRIPT"
  sed -i "s|%ACCOUNT%|${SLURM_ACCOUNT}|g" "$INDEX_SCRIPT"
  sed -i "s|%TIME_INDEX%|${SLURM_TIME_INDEX}|g" "$INDEX_SCRIPT"
  sed -i "s|%MEM_INDEX%|${SLURM_MEM_INDEX}|g" "$INDEX_SCRIPT"
  sed -i "s|%EMAIL%|${NOTIFY_EMAIL}|g" "$INDEX_SCRIPT"
  sed -i "s|%MODULE_STACK%|${MODULE_STACK}|g" "$INDEX_SCRIPT"
  sed -i "s|%BWA_MODULE%|${BWA_MODULE}|g" "$INDEX_SCRIPT"

  chmod +x "$INDEX_SCRIPT"
  INDEX_JOB_ID=$(sbatch "$INDEX_SCRIPT" | awk '{print $NF}')
  echo "  Index job submitted: $INDEX_JOB_ID"

  QUERY_SCRIPT="${REF_WORK_DIR}/run_star_${REF_CODE}_queries.slurm"
  cat > "$QUERY_SCRIPT" << 'SLURM_EOF'
#!/bin/bash
#SBATCH --job-name=STAR_ref_%REF_CODE%_queries
#SBATCH --account=%ACCOUNT%
#SBATCH --time=%TIME_QUERY%
#SBATCH --cpus-per-task=%CORES_ALIGN%
#SBATCH --mem=%MEM_QUERY%
#SBATCH --array=1-9%QUERY_ARRAY_CONCURRENCY%
#SBATCH --output=%LOGS_DIR%/STAR_%REF_CODE%_queries_%A_%a.out
#SBATCH --error=%LOGS_DIR%/STAR_%REF_CODE%_queries_%A_%a.err
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=%EMAIL%

set -euo pipefail
cd %WORK_DIR%

module load %MODULE_STACK%
module load %SAMTOOLS_MODULE%
module load %BWA_MODULE%

QUERY_LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" Control_queries.tsv)
if [[ -z "${QUERY_LINE//[[:space:]]/}" ]]; then
  echo "ERROR: empty query entry in Control_queries.tsv for array task ${SLURM_ARRAY_TASK_ID}"
  exit 1
fi
IFS=$'\t' read -r QUERY_FASTA QUERY_NAME <<< "$QUERY_LINE"
if [[ -z "${QUERY_FASTA:-}" || -z "${QUERY_NAME:-}" ]]; then
  echo "ERROR: malformed query entry in Control_queries.tsv for array task ${SLURM_ARRAY_TASK_ID}: $QUERY_LINE"
  exit 1
fi

echo "[$(date)] STAR alignment starting: ${QUERY_NAME} vs %REF_NAME% in $PWD"
mkdir -p "${QUERY_NAME}"
cd "${QUERY_NAME}"

bwa mem \
  -t %CORES_ALIGN% \
  -B 3 \
  -O 4,4 \
  ../reference.fas \
  "$QUERY_FASTA" | \
samtools view \
  -F 2048 \
  -bq 2 \
  -h | \
samtools sort \
  -@ %CORES_ALIGN% \
  -o "${QUERY_NAME}_filtered_sorted.bam"

samtools consensus \
  -f fasta \
  --min-MQ 30 \
  --min-BQ 30 \
  -o "${QUERY_NAME}_filtered_sorted.fasta" "${QUERY_NAME}_filtered_sorted.bam"

csplit \
  -s -n 1 --prefix="${QUERY_NAME}_Scaffold" \
  -z "${QUERY_NAME}_filtered_sorted.fasta" '/>/' '{*}'

ls "${QUERY_NAME}_Scaffold"* 2>/dev/null | \
xargs -n1 sed -i "1s/.*/>${QUERY_NAME}/"

echo "[$(date)] STAR alignment complete for ${QUERY_NAME} vs %REF_NAME%"
SLURM_EOF

    sed -i "s|%REF_CODE%|${REF_CODE}|g" "$QUERY_SCRIPT"
    sed -i "s|%REF_NAME%|${REF_NAME}|g" "$QUERY_SCRIPT"
    sed -i "s|%WORK_DIR%|${REF_WORK_DIR}|g" "$QUERY_SCRIPT"
    sed -i "s|%LOGS_DIR%|${STAR_LOGS_DIR}|g" "$QUERY_SCRIPT"
    sed -i "s|%ACCOUNT%|${SLURM_ACCOUNT}|g" "$QUERY_SCRIPT"
    sed -i "s|%TIME_QUERY%|${SLURM_TIME_QUERY}|g" "$QUERY_SCRIPT"
    sed -i "s|%CORES_ALIGN%|${SLURM_CORES_ALIGN}|g" "$QUERY_SCRIPT"
    sed -i "s|%MEM_QUERY%|${SLURM_MEM_QUERY}|g" "$QUERY_SCRIPT"
    sed -i "s|%EMAIL%|${NOTIFY_EMAIL}|g" "$QUERY_SCRIPT"
    sed -i "s|%MODULE_STACK%|${MODULE_STACK}|g" "$QUERY_SCRIPT"
    sed -i "s|%SAMTOOLS_MODULE%|${SAMTOOLS_MODULE}|g" "$QUERY_SCRIPT"
    sed -i "s|%BWA_MODULE%|${BWA_MODULE}|g" "$QUERY_SCRIPT"
    sed -i "s|%QUERY_ARRAY_CONCURRENCY%|%${SLURM_QUERY_ARRAY_CONCURRENCY}|g" "$QUERY_SCRIPT"

    chmod +x "$QUERY_SCRIPT"
    if grep -q "reformat.sh" "$QUERY_SCRIPT"; then
      echo "ERROR: reformat.sh detected in $QUERY_SCRIPT — skipping submission for $REF_CODE"
      continue
    fi
    if grep -qE '^module load\s*$' "$QUERY_SCRIPT"; then
      echo "ERROR: empty 'module load' line detected in $QUERY_SCRIPT — skipping submission for $REF_CODE"
      continue
    fi
    if grep -qE 'bbmap|bbtools|samtools/1.19' "$QUERY_SCRIPT"; then
      echo "ERROR: disallowed module found in $QUERY_SCRIPT — skipping submission for $REF_CODE"
      continue
    fi

  QUERY_ARRAY_JOB_ID=$(sbatch --dependency=afterok:${INDEX_JOB_ID} "$QUERY_SCRIPT" | awk '{print $NF}')
  echo "  Query array job submitted: $QUERY_ARRAY_JOB_ID (9 species, throttled)"

  ASSEMBLE_SCRIPT="${REF_WORK_DIR}/run_star_${REF_CODE}_assemble.slurm"
  cat > "$ASSEMBLE_SCRIPT" << 'SLURM_EOF'
#!/bin/bash
#SBATCH --job-name=STAR_ref_%REF_CODE%_assemble
#SBATCH --account=%ACCOUNT%
#SBATCH --time=%TIME_ASSEMBLE%
#SBATCH --cpus-per-task=1
#SBATCH --mem=%MEM_ASSEMBLE%
#SBATCH --output=%LOGS_DIR%/STAR_%REF_CODE%_assemble.out
#SBATCH --error=%LOGS_DIR%/STAR_%REF_CODE%_assemble.err
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=%EMAIL%

set -euo pipefail
cd %WORK_DIR%

module load %MODULE_STACK%

echo "[$(date)] Building multi-alignment files for %REF_NAME% in $PWD"
for i in $(seq 0 $((%NUM_SCAFFOLDS%-1))); do
  cat */*_Scaffold$i 2>/dev/null | \
  awk '/^>/ {printf("\n%s\n",$0);next } { printf("%s",$0)} END {printf("\n")}' | \
  tail -n+2 > "Scaffold${i}_GERP_formatted.mfa" || true
done

cp Scaffold*_GERP_formatted.mfa %RESULT_DIR%/
echo "[$(date)] MFA assembly complete for %REF_NAME%"
SLURM_EOF

  sed -i "s|%REF_CODE%|${REF_CODE}|g" "$ASSEMBLE_SCRIPT"
  sed -i "s|%REF_NAME%|${REF_NAME}|g" "$ASSEMBLE_SCRIPT"
  sed -i "s|%WORK_DIR%|${REF_WORK_DIR}|g" "$ASSEMBLE_SCRIPT"
  sed -i "s|%RESULT_DIR%|${REF_RESULT_DIR}|g" "$ASSEMBLE_SCRIPT"
  sed -i "s|%LOGS_DIR%|${STAR_LOGS_DIR}|g" "$ASSEMBLE_SCRIPT"
  sed -i "s|%ACCOUNT%|${SLURM_ACCOUNT}|g" "$ASSEMBLE_SCRIPT"
  sed -i "s|%TIME_ASSEMBLE%|${SLURM_TIME_ASSEMBLE}|g" "$ASSEMBLE_SCRIPT"
  sed -i "s|%MEM_ASSEMBLE%|${SLURM_MEM_ASSEMBLE}|g" "$ASSEMBLE_SCRIPT"
  sed -i "s|%EMAIL%|${NOTIFY_EMAIL}|g" "$ASSEMBLE_SCRIPT"
  sed -i "s|%MODULE_STACK%|${MODULE_STACK}|g" "$ASSEMBLE_SCRIPT"
  sed -i "s|%NUM_SCAFFOLDS%|${NUM_SCAFFOLDS}|g" "$ASSEMBLE_SCRIPT"

  chmod +x "$ASSEMBLE_SCRIPT"
  ASSEMBLE_JOB_ID=$(sbatch --dependency=afterok:${QUERY_ARRAY_JOB_ID} "$ASSEMBLE_SCRIPT" | awk '{print $NF}')

  SUBMITTED_JOBS+=("${REF_CODE}:index=${INDEX_JOB_ID},queries=${QUERY_ARRAY_JOB_ID},assemble=${ASSEMBLE_JOB_ID}")
  echo "  Assembly job submitted: $ASSEMBLE_JOB_ID"
  echo ""
done

echo "[$(date)] All STAR jobs submitted"
echo ""
echo "Submitted jobs:"
for job_pair in "${SUBMITTED_JOBS[@]}"; do
  echo "  $job_pair"
done
echo ""
echo "Work directories: $STAR_WORK_DIR/STAR_*_ref"
echo "Result directories: $STAR_RESULTS_DIR/STAR_*_ref"
echo "SLURM logs: $STAR_LOGS_DIR/"
echo ""
echo "Next steps:"
echo "  1. Monitor jobs: squeue -u $(whoami)"
echo "  2. After assembly jobs complete, run: bash run_star_multiref_gerp.sh"
echo ""
