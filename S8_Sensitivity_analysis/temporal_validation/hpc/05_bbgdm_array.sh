#!/bin/bash
###############################################################################
# 05_bbgdm_array.sh
# SLURM array job — run 05_run_bbgdm.R once per study on Puhti
#
# Each array element processes exactly one study (all three models A/B/C).
# Checkpoints inside 05_run_bbgdm.R make individual jobs safely resumable:
# if a job is killed mid-run, resubmitting will skip already-completed models.
#
# USAGE
#   cd $PROJ_ROOT/S8_Sensitivity_analysis/temporal_validation/hpc
#   sbatch 05_bbgdm_array.sh
#
# BEFORE FIRST RUN
#   1. Set PROJ_ROOT below to your scratch path on Puhti.
#   2. Set SBATCH --account to your CSC project (project_XXXXXXX).
#   3. Make sure all R packages are installed in your personal library
#      (see install_packages.R in this folder).
###############################################################################

#SBATCH --job-name=bbgdm
#SBATCH --output=logs/bbgdm_%A_%a.out
#SBATCH --error=logs/bbgdm_%A_%a.err
#SBATCH --array=0-11           # 12 studies (indices 0..11)
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1      # BBGDM is serial; no benefit from >1 core
#SBATCH --mem=32G              # peak RAM per study; 32 G is safe for all 12
#SBATCH --time=12:00:00        # 12 h; large studies with 999 boots need ~8 h
#SBATCH --partition=small
#SBATCH --account=project_2004932

# ── Paths ─────────────────────────────────────────────────────────────────────
PROJ_ROOT="/scratch/project_2004932/HIATE"
TEMPORAL_DIR="$PROJ_ROOT/S8_Sensitivity_analysis/temporal_validation"
SCRIPT="$TEMPORAL_DIR/scripts/05_run_bbgdm.R"

# ── Study IDs (must match the sub-directories in data/) ───────────────────────
STUDY_IDS=(67 217 372 376 377 593 634 676 682 697 702 768)
SID=${STUDY_IDS[$SLURM_ARRAY_TASK_ID]}

echo "========================================"
echo "Array task : $SLURM_ARRAY_TASK_ID"
echo "Study ID   : $SID"
echo "Node       : $SLURMD_NODENAME"
echo "Started    : $(date)"
echo "========================================"

# ── Derived paths ─────────────────────────────────────────────────────────────
export PROJ_ROOT
export DATA_DIR="$TEMPORAL_DIR/data/intermediate"
export MODEL_DIR="$TEMPORAL_DIR/outputs/models"

# ── Set working directory and create log dir ──────────────────────────────────
cd "$TEMPORAL_DIR/hpc"
mkdir -p logs

# ── Load R environment ────────────────────────────────────────────────────────
module load r-env-singularity

# ── Run ───────────────────────────────────────────────────────────────────────
srun singularity_wrapper exec Rscript "$SCRIPT" "$SID"

echo "Finished : $(date)"
