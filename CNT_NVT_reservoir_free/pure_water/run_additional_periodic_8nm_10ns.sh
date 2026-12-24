#!/bin/bash
#SBATCH --job-name=cnt_pure_water_8nm_10ns
#SBATCH --array=0-3
#SBATCH --output=slurm_pure_water_8nm_%A_%a.out
#SBATCH --error=slurm_pure_water_8nm_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-gpu=6
#SBATCH --gres=gpu:1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=04:00:00
#SBATCH --partition=gpu
#SBATCH --nodelist=xgpu11

set -euo pipefail

pure_water_dir="${SLURM_SUBMIT_DIR}"
sizes=(12 22 30 40)
index="${sizes[${SLURM_ARRAY_TASK_ID}]}"
root="${pure_water_dir}/cnt_${index}_${index}_periodic_8nm"

export SLURM_SUBMIT_DIR="${root}/NVT_pme09"
export CNT_NVT_ANALYSIS_FROM_NS=0

exec bash "${pure_water_dir}/cnt_10_10_periodic_8nm/NVT/run.sh" -notunepme
