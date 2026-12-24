#!/bin/bash
set -euo pipefail
cd /scratch/yingyiz94/CNT_NVT_reservoir_free/saltwater_NaCl/gk40
exec 9>submit.lock
flock -n 9
if [[ -s resume_45.jobid ]];then cat resume_45.jobid; exit 0;fi
id=$(sbatch --parsable --array=4,5 --job-name=GKretry --cpus-per-task=2 --mem=24G --time=08:00:00 run.sh gk)
echo "${id%%;*}" >resume_45.jobid
echo "Submitted batch job $id"
