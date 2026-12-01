#!/bin/bash
#SBATCH --job-name=admixture_K1e
#SBATCH --account=def-barrett
#SBATCH --cpus-per-task=8
#SBATCH --time=7-00:00:00
#SBATCH --mem=200G
#SBATCH --output=/home/paiges/scratch/Hamlets/scripts/slurm_logs/admixture_K1e_%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=paige.smallman@mail.mcgill.ca

# Load modules
module load StdEnv/2020
module load admixture/1.3.0

ADMIXTURE_DIR="/home/paiges/projects/rrg-barrett/paiges/Hamlets/processed_data/admixture_phyps2e"
PREFIX="phyps2e_clean_nomiss_numeric"

if [ ! -d "$ADMIXTURE_DIR" ]; then
    echo "ERROR: Directory $ADMIXTURE_DIR does not exist!"
    exit 1
fi

if [ ! -f "${ADMIXTURE_DIR}/${PREFIX}.bed" ]; then
    echo "ERROR: File ${ADMIXTURE_DIR}/${PREFIX}.bed does not exist!"
    exit 1
fi

cd "$ADMIXTURE_DIR"

# Clean up any partial files from previous failed attempts
rm -f *.1.Q *.1.P log1e.out

# Run ADMIXTURE for K=1 only
K=1
echo "Running ADMIXTURE for K=$K..."
admixture --cv "${PREFIX}.bed" "$K" -j8 | tee "log${K}e.out"

# Collect CV error for this run
grep "CV error" log1e.out >> cv_errors.txt
