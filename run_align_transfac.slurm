#!/bin/bash
# ==============================================================================
# SLURM JOB SCRIPT: run_align_transfac.slurm
# Purpose: Runs align_transfac_motifs.py on an HPC cluster via SLURM.
# Submit with: sbatch run_align_transfac.slurm
# ==============================================================================

#SBATCH --job-name=transfac_align          # Job name shown in squeue
#SBATCH --output=transfac_align_%j.out     # Standard output log (%j = Job ID)
#SBATCH --error=transfac_align_%j.err      # Error log (%j = Job ID)
#SBATCH --partition=general-compute                # <-- CHANGE to your HPC partition (check with 'sinfo')
#SBATCH --nodes=1                          # Run on 1 compute node
#SBATCH --ntasks=1                         # 1 task
#SBATCH --cpus-per-task=1                  # 1 CPU core
#SBATCH --mem=8G                           # Memory limit (increase to 16G+ for >500 motifs)
#SBATCH --time=02:00:00                    # Max runtime (HH:MM:SS)
##SBATCH --mail-type=END,FAIL              # Optional: uncomment to get email notifications
##SBATCH --mail-user=your_email@domain.edu # Optional: uncomment & add your email
#SBATCH --account=mjbuck
#SBATCH --qos=general-compute

# Stop the script immediately if any command fails
set -euo pipefail

echo "=========================================="
echo "Job ID      : ${SLURM_JOB_ID}"
echo "Node        : $(hostname)"
echo "Start Time  : $(date)"
echo "=========================================="

# --- 1. Load Python / Environment (Edit to match your HPC setup) ---
# Examples (uncomment whichever your HPC uses):
# module purge
# module load python/3.10
# source /home/$USER/venv/bin/activate
# OR if using Conda:
# module load anaconda3
# conda activate bioinfo_env

# Verify Python and openpyxl are available
python3 --version
python3 -c "import openpyxl; print('openpyxl version:', openpyxl.__version__)" || \
    echo "WARNING: openpyxl not found. Run 'pip install --user openpyxl' before submitting if .xlsx files are needed."

# --- 2. Define Input & Output Pathways ---
SCRIPT_PATH="/user/bdn2/Vertebrate_scripts_1215/align_transfac_motifs.py"
INPUT_FILE="/user/bdn2/Vertebrate_output_1215/vertebrate_transfac_merged_2026-12-15_11-41-28.transfac"
OUTPUT_DIR="/user/bdn2/Vertebrate_output_1215"

MIN_OVERLAP=4
PVAL_CUTOFF=1.0
PREFIX="transfac"

# --- 3. Run the Python Alignment Script ---
python3 "${SCRIPT_PATH}" \
    --input "${INPUT_FILE}" \
    --output "${OUTPUT_DIR}" \
    --min-overlap "${MIN_OVERLAP}" \
    --pval-cutoff "${PVAL_CUTOFF}" \
    --prefix "${PREFIX}"

echo "=========================================="
echo "End Time    : $(date)"
echo "Job finished successfully!"
echo "=========================================="
