#!/bin/bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1
label=$1
../../gmx_builder_env/bin/python -c 'import build_series as b, sys;b.idx=40;assert sys.argv[1] in b.CONCENTRATIONS;b.build_system(sys.argv[1])' "$label"
bash prepare_em.sh "cnt_40_40_NaCl_${label/./p}_periodic_8nm"
echo READY
