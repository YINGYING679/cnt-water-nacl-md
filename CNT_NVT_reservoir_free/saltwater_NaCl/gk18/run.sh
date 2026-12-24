#!/bin/bash
#SBATCH --job-name=GK18
#SBATCH --array=0-17%4
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=GK18_%A_%a.log
#SBATCH --mail-type=END,FAIL
set -euo pipefail
cd /scratch/yingyiz94/CNT_NVT_reservoir_free/saltwater_NaCl/gk18
if [[ ${1:-} == --submit ]];then
 exec 9>submit.lock
 flock -n 9
 if [[ -s jobid ]];then cat jobid;exit 0;fi
 id=$(sbatch --parsable run.sh)
 echo "$id" >jobid
 echo "Submitted batch job $id"
 exit 0
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.mpl_${SLURM_ARRAY_TASK_ID}"
py=../../../gmx_builder_env/bin/python
"$py" analyze.py "$SLURM_ARRAY_TASK_ID"
"$py" collect.py
