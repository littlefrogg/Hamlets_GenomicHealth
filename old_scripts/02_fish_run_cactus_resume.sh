#!/bin/bash
#SBATCH --job-name=cactus_fish_resume
#SBATCH --time=7-00:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=2000G
#SBATCH --output=cactus_fish_resume_%j.log
#SBATCH --error=cactus_fish_resume_%j.err
#SBATCH --account=def-barrett
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca
#SBATCH --signal=B:USR1@600

# Resumes the existing Cactus/Toil job store from the run that hit the
# 72h walltime limit (originally submitted as job 175632). Always points
# at that SAME fixed job store / workDir, regardless of the SLURM_JOB_ID
# of the current attempt, and always passes --restart.
#
# If this run also hits its walltime limit, SLURM sends SIGUSR1 ~600s
# before the hard kill (via --signal=B:USR1@600). The trap below catches
# that, resubmits this same script, and exits cleanly -- so the chain
# continues across as many walltime windows as it takes, without you
# needing to intervene.

set -uo pipefail
# NOTE: deliberately NOT using -e here, so the trap/resubmit logic at the
# bottom always gets a chance to run even if a command errors.

BASE_DIR="/home/paiges/scratch/Hamlets"
SCRIPT_DIR="${BASE_DIR}/scripts/PhyloP/my_PhyloP_scripts/conservation"
SEQFILE="${SCRIPT_DIR}/cactus_fish/seqfile.txt"
HAL_OUTPUT="${SCRIPT_DIR}/cactus_fish/cactus_fish.hal"
CACTUS_HOME="${BASE_DIR}/cactus"

# --- FIXED job store / workDir from the original run (job 175632) ---
# This is the one part that must NOT be derived from the current
# SLURM_JOB_ID -- it has to keep pointing at the same Toil job store
# every time this script runs, or --restart has nothing to resume.
RESTART_WORK_DIR="${SCRIPT_DIR}/cactus_fish/work_175632"
JOB_STORE="${RESTART_WORK_DIR}/cactus_progressive_175632"

THIS_SCRIPT="$(readlink -f "${BASH_SOURCE[0]}")"

echo "=========================================="
echo "Cactus Alignment RESUME: Hamlets + Zebrafish"
echo "=========================================="
echo "Seqfile:      ${SEQFILE}"
echo "HAL output:   ${HAL_OUTPUT}"
echo "Job store:    ${JOB_STORE}"
echo "Work dir:     ${RESTART_WORK_DIR}"
echo "SLURM Job ID: ${SLURM_JOB_ID}"
echo "Walltime:     7 days (this attempt)"
echo "=========================================="
echo ""

if [[ ! -d "${JOB_STORE}" ]]; then
    echo "ERROR: Expected job store not found: ${JOB_STORE}" >&2
    echo "This script only resumes an existing run -- it will not start a fresh one." >&2
    exit 1
fi

mkdir -p "${RESTART_WORK_DIR}"
export TMPDIR="${RESTART_WORK_DIR}/tmp"
mkdir -p "${TMPDIR}"

module purge
module load StdEnv/2023 gcc/12.3 intel/2025.2.0 xml-libxml/2.0208 hdf5/1.14.6 flexiblas/3.4.5 blis/2.0
source "${CACTUS_HOME}/cactus_env/bin/activate"

export PATH="${CACTUS_HOME}/bin:${PATH}"
export PYTHONPATH="${CACTUS_HOME}/lib:${PYTHONPATH:-}"
export LD_LIBRARY_PATH="${CACTUS_HOME}/lib:${LD_LIBRARY_PATH:-}"

export CPATH="/cvmfs/soft.computecanada.ca/nix/store/7phdqs7mpisbaf6hy2c6rwqi2amzkmwq-libxml2-2.9.4-dev/include/libxml2:${CPATH:-}"
export LIBRARY_PATH="/home/paiges/scratch/Hamlets/libxml2-runtime:${LIBRARY_PATH:-}"
export LD_LIBRARY_PATH="/home/paiges/scratch/Hamlets/libxml2-runtime:${LD_LIBRARY_PATH:-}"

# --- Resubmit-on-timeout trap ---
# SLURM sends SIGUSR1 ~600s before the hard walltime kill (per
# --signal=B:USR1@600 above). When that happens, resubmit this exact
# script (same fixed job store) and exit -- the next job picks up
# right where Toil's checkpointing left off.
CACTUS_PID=""
resubmit_and_exit() {
    echo ""
    echo "[$(date)] Caught SIGUSR1 -- walltime nearly up. Resubmitting to continue..." >&2
    if [[ -n "${CACTUS_PID}" ]]; then
        kill -TERM "${CACTUS_PID}" 2>/dev/null || true
    fi
    sbatch "${THIS_SCRIPT}"
    echo "[$(date)] Resubmitted. Exiting this attempt cleanly." >&2
    exit 0
}
trap resubmit_and_exit USR1

echo "Resuming Cactus progressive alignment..."
echo "Start time: $(date)"
echo ""

cactus \
    "${JOB_STORE}" \
    "${SEQFILE}" \
    "${HAL_OUTPUT}" \
    --binariesMode local \
    --realTimeLogging true \
    --maxCores "${SLURM_CPUS_PER_TASK}" \
    --maxMemory 1500G \
    --workDir "${RESTART_WORK_DIR}" \
    --restart \
    2>&1 | tee -a "${SCRIPT_DIR}/cactus_fish_resume_run_${SLURM_JOB_ID}.log" &
CACTUS_PID=$!

wait "${CACTUS_PID}"
CACTUS_EXIT=$?

echo ""
echo "Cactus exit code: ${CACTUS_EXIT}"

if [[ ${CACTUS_EXIT} -eq 0 && -f "${HAL_OUTPUT}" ]]; then
    SIZE=$(du -h "${HAL_OUTPUT}" | cut -f1)
    echo "✓ Cactus alignment complete: ${HAL_OUTPUT} (${SIZE})"

    halStats "${HAL_OUTPUT}" 2>&1 | head -5 || {
        echo "WARNING: Could not verify HAL file with halStats" >&2
    }

    echo ""
    echo "=========================================="
    echo "Cactus Alignment Complete"
    echo "=========================================="
    echo "HAL file: ${HAL_OUTPUT}"
    echo "End time: $(date)"
    echo ""
    echo "Next steps:"
    echo "  sbatch 03_fish_extract_ancestral_alleles.sh"
    echo "  sbatch 04_fish_extract_halstats.sh"
    echo "=========================================="
    exit 0
else
    echo "ERROR: Cactus alignment failed or output HAL not found (exit ${CACTUS_EXIT})" >&2
    echo "If this was a walltime kill rather than a real failure, the SIGUSR1" >&2
    echo "trap above should have already resubmitted automatically." >&2
    exit 1
fi
