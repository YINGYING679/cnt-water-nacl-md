#!/bin/bash
#SBATCH --array=0-6
#SBATCH --ntasks=1
#SBATCH --output=bulk_%x_%A_%a.log
#SBATCH --mail-type=END,FAIL
set -euo pipefail
cd /scratch/yingyiz94/CNT_NVT_reservoir_free/bulk_reference
base=$PWD
labels=(pure 0p2M 1M 2M 3M 4M 5M)
if [[ ${1:-} == --submit ]];then
 exec 9>submit.lock
 flock -n 9
 if [[ ! -s md.jobid ]];then
  for d in "${labels[@]}";do
   [[ -s $d/warm.tpr && ! -e $d/warm.log ]] || { echo "Check $d before submission";exit 1; }
  done
  md=$(sbatch --parsable --job-name=BulkMD --partition=gpu --gres=gpu:1 --nodelist=xgpu18 --cpus-per-gpu=6 --mem-per-cpu=2G --time=04:00:00 run_bulk.sh md)
  echo "${md%%;*}" >md.jobid
 fi
 md=$(cat md.jobid)
 echo "MD array $md"
 if [[ ! -s gk.jobid ]];then
  gk=$(sbatch --parsable --dependency=aftercorr:"$md" --kill-on-invalid-dep=yes --job-name=BulkGK --cpus-per-task=2 --mem=24G --time=04:00:00 run_bulk.sh gk)
  echo "${gk%%;*}" >gk.jobid
 fi
 echo "GK array $(cat gk.jobid)"
 exit 0
fi
cd "${labels[${SLURM_ARRAY_TASK_ID:?}]}"
echo "$PWD"
export OPENBLAS_NUM_THREADS=1
if [[ $1 == gk ]];then
 export OMP_NUM_THREADS=1
 "$base/../../gmx_builder_env/bin/python" ../bulk_gk.py
 cat analysis/summary.csv
 exit 0
fi
[[ $1 == md ]]
set +u
source /etc/profile
set -eo pipefail
module purge
module load gromacs/single/cuda/2025.1
set -u
export OMP_NUM_THREADS="${SLURM_CPUS_PER_GPU:-6}"
last=warm
for s in warm npt prod;do
 if [[ ! -f $s.tpr ]]; then
  gmx grompp -c "$last.gro" -t "$last.cpt" -f "$s.mdp" -p topol.top -o "$s.tpr" -po "${s}_out.mdp"
 fi
 if [[ ! -s $s.gro ]];then
  flags=()
  if [[ -s $s.cpt ]];then flags=(-cpi "$s.cpt" -append); fi
  gmx mdrun -ntmpi 1 -ntomp "$OMP_NUM_THREADS" -nb gpu -pme gpu -notunepme -deffnm "$s" -cpt 10 "${flags[@]}"
 fi
 [[ -s $s.gro && -s $s.cpt ]]
 grep -q 'Finished mdrun' "$s.log"
 last=$s
done
printf 'Temperature\nPressure\nDensity\nVolume\n0\n' | gmx energy -f npt.edr -o npt_diagnostics.xvg >npt_diagnostics.log 2>&1
printf 'Temperature\nPressure\n0\n' | gmx energy -f prod.edr -o prod_diagnostics.xvg >prod_diagnostics.log 2>&1
