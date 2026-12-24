#!/bin/bash
#SBATCH --job-name=water10_GK
#SBATCH --output=water10_GK_%j.out
#SBATCH --error=water10_GK_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-gpu=6
#SBATCH --mem-per-cpu=2G
#SBATCH --partition=gpu
#SBATCH --nodelist=xgpu18
#SBATCH --time=04:00:00
#SBATCH --mail-type=END,FAIL
set -euo pipefail
cd /scratch/yingyiz94/CNT_NVT_reservoir_free/pure_water/cnt_10_10_periodic_8nm/NVT_GK_10ns
if [[ ${1:-} == --submit ]];then
 exec 9>submit.lock
 flock -n 9
 if [[ -s jobid ]];then cat jobid;exit 0;fi
 [[ -s nvt.tpr && ! -e nvt.log ]]
 id=$(sbatch --parsable run.sh)
 echo "$id" >jobid
 echo "Submitted batch job $id"
 exit 0
fi
export SLURM_SUBMIT_DIR="$PWD" CNT_NVT_ANALYSIS_FROM_NS=0 OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.mpl"
bash ../NVT/run.sh -notunepme
../../../../gmx_builder_env/bin/python water_gk.py
cat analysis/MSD_vs_GK.csv
