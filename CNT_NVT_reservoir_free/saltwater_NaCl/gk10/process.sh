#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1
for tag in 5M 4M 3M 2M 1M 0p2M;do
 until [[ -e gk10/$tag.npy ]] && grep -q '^done' gk10/$tag.log;do
   if grep -q Traceback gk10/$tag.log;then exit 1;fi
   sleep 4
 done
 ../../gmx_builder_env/bin/python gk10/correlate.py "$tag"
done
