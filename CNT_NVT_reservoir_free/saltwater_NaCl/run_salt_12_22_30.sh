#!/bin/bash
#SBATCH --job-name=cnt_salt_12_22_30
#SBATCH --array=0-17
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-gpu=6
#SBATCH --gres=gpu:1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=04:00:00
#SBATCH --partition=gpu
#SBATCH --nodelist=xgpu18
#SBATCH --output=slurm_salt_%A_%a.out
#SBATCH --error=slurm_salt_%A_%a.err
#SBATCH --mail-type=END,FAIL
set -euo pipefail
base=/scratch/yingyiz94/CNT_NVT_reservoir_free/saltwater_NaCl
cd "$base"
sizes=(12 22 30)
labels=(0p2M 1M 2M 3M 4M 5M)
run_dir() {
 local i=${sizes[$1/6]}
 echo "$base/cnt_${i}_${i}_NaCl_${labels[$1%6]}_periodic_8nm/NVT_pme09"
}
if [[ ${1:-} == --submit ]]; then
 exec 9>salt_12_22_30.lock
 flock -n 9
 [[ ! -s salt_12_22_30.jobid ]] || { cat salt_12_22_30.jobid; exit 1; }
 for k in {0..17};do
  d=$(run_dir "$k")
  [[ -s "$d/nvt.tpr" && ! -e "$d/nvt.log" ]] || { echo "Check $d before submitting";exit 1; }
 done
 id=$(sbatch --parsable run_salt_12_22_30.sh)
 echo "$id" >salt_12_22_30.jobid
 echo "Submitted batch job $id"
 exit 0
fi
k=${SLURM_ARRAY_TASK_ID:?}
(( k>=0 && k<18 ))
d=$(run_dir "$k")
echo "$k $d"
[[ -s $d/nvt.tpr && ! -e $d/nvt.log ]] || exit 1
export SLURM_SUBMIT_DIR="$d" CNT_NVT_ANALYSIS_FROM_NS=0 OPENBLAS_NUM_THREADS=1
exec bash "$base/../pure_water/cnt_10_10_periodic_8nm/NVT/run.sh" -notunepme
