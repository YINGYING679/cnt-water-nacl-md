#!/bin/bash
#SBATCH --job-name=waterGK
#SBATCH --output=waterGK_%A_%a.log
#SBATCH --array=0-3
#SBATCH --time=04:00:00
#SBATCH --ntasks=1
#SBATCH --mail-type=END,FAIL
set -euo pipefail
cd /scratch/yingyiz94/CNT_NVT_reservoir_free/pure_water
sizes=(12 22 30 40)
if [[ ${1:-} == --submit ]];then
 exec 9>pure_gk.lock
 flock -n 9
 if [[ ! -s pure_gk_md.jobid ]];then
  for i in "${sizes[@]}";do
   d=cnt_${i}_${i}_periodic_8nm/NVT_GK_10ns
   [[ -s $d/nvt.tpr && ! -e $d/nvt.log ]] || exit 1
  done
  md=$(sbatch --parsable --partition=gpu --gres=gpu:1 --nodelist=xgpu18 --cpus-per-gpu=6 --mem-per-cpu=2G run_pure_gk.sh md)
  echo "${md%%;*}" >pure_gk_md.jobid
 fi
 md=$(cat pure_gk_md.jobid)
 echo "MD array $md"
 if [[ ! -s pure_gk_cpu.jobid ]];then
  cpu=$(sbatch --parsable --dependency=aftercorr:"$md" --kill-on-invalid-dep=yes --job-name=waterVACF --cpus-per-task=2 --mem=12G --time=08:00:00 run_pure_gk.sh vacf)
  echo "${cpu%%;*}" >pure_gk_cpu.jobid
 fi
 echo "VACF array $(cat pure_gk_cpu.jobid)"
 exit 0
fi
i=${sizes[${SLURM_ARRAY_TASK_ID:?}]}
cd "cnt_${i}_${i}_periodic_8nm/NVT_GK_10ns"
export OPENBLAS_NUM_THREADS=1 CNT_NVT_ANALYSIS_FROM_NS=0 SLURM_SUBMIT_DIR="$PWD" MPLCONFIGDIR="$PWD/.mpl"
case "$1" in
 md) exec bash ../../cnt_10_10_periodic_8nm/NVT/run.sh -notunepme ;;
 vacf) ../../../../gmx_builder_env/bin/python ../../pure_gk.py
       cat analysis/MSD_vs_GK.csv ;;
 *) exit 2 ;;
esac
