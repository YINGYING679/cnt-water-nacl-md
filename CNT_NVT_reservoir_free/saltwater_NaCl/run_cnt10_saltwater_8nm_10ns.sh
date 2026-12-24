#!/bin/bash
#SBATCH --job-name=cnt1010_NaCl_8nm_10ns
#SBATCH --array=0-5
#SBATCH --output=slurm_cnt1010_NaCl_8nm_%A_%a.out
#SBATCH --error=slurm_cnt1010_NaCl_8nm_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-gpu=6
#SBATCH --gres=gpu:1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=04:00:00
#SBATCH --partition=gpu
#SBATCH --nodelist=xgpu11

set -euo pipefail

saltwater_dir="${SLURM_SUBMIT_DIR}"
concentrations=(0p2M 1M 2M 3M 4M 5M)
concentration="${concentrations[${SLURM_ARRAY_TASK_ID}]}"
root="${saltwater_dir}/cnt_10_10_NaCl_${concentration}_periodic_8nm"

export SLURM_SUBMIT_DIR="${root}/NVT_pme09"
export CNT_NVT_ANALYSIS_FROM_NS=0

bash "${saltwater_dir}/../pure_water/cnt_10_10_periodic_8nm/NVT/run.sh" -notunepme
workspace_dir="$(cd "${saltwater_dir}/../.." && pwd)"
exec "${workspace_dir}/gmx_builder_env/bin/python" "${saltwater_dir}/analyze_cnt10_conductivity.py" \
    --nvt-dir "${SLURM_SUBMIT_DIR}"
