#!/bin/bash
#SBATCH --array=0-5
#SBATCH --ntasks=1
#SBATCH --output=cnt40_%x_%A_%a.log
#SBATCH --mail-type=END,FAIL
set -euo pipefail
cd /scratch/yingyiz94/CNT_NVT_reservoir_free/saltwater_NaCl/gk40
base=$(dirname "$PWD")
labels=(0p2M 1M 2M 3M 4M 5M)
dir_for() { echo "$base/cnt_40_40_NaCl_${labels[$1]}_periodic_8nm/NVT_pme09"; }
if [[ ${1:-} == --submit ]];then
 exec 9>submit.lock
 flock -n 9
 if [[ ! -s md.jobid ]];then
  [[ $(wc -l < ../series_40.csv) == 7 ]]
  for k in {0..5}; do
   d=$(dir_for "$k")
   [[ -s $d/nvt.tpr && ! -e $d/nvt.log ]] || { echo "Check $d";exit 1; }
  done
  md=$(sbatch --parsable --job-name=NaClMD --partition=gpu --gres=gpu:1 --nodelist=xgpu18 --cpus-per-gpu=6 --mem-per-cpu=2G --time=04:00:00 run.sh md)
  echo "${md%%;*}" >md.jobid
 fi
 md=$(cat md.jobid)
 echo "MD array $md"
 if [[ ! -s gk.jobid ]];then
  cpu=$(sbatch --parsable --dependency=aftercorr:"$md" --kill-on-invalid-dep=yes --job-name=NaClGK --cpus-per-task=2 --mem=12G --time=08:00:00 run.sh gk)
  echo "${cpu%%;*}" >gk.jobid
 fi
 echo "GK array $(cat gk.jobid)"
 exit 0
fi
k=${SLURM_ARRAY_TASK_ID:?}
d=$(dir_for "$k")
export OPENBLAS_NUM_THREADS=1
echo "$d"
case "$1" in
 md)
   export CNT_NVT_ANALYSIS_FROM_NS=0 SLURM_SUBMIT_DIR="$d"
   exec bash "$base/../pure_water/cnt_10_10_periodic_8nm/NVT/run.sh" -notunepme ;;
 gk)
   export OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.mpl_$k" XDG_CACHE_HOME="$PWD/.cache_$k"
   py="$base/../../gmx_builder_env/bin/python"
   "$py" analyze.py "$k"
   "$py" collect.py ;;
 *) exit 2 ;;
esac
