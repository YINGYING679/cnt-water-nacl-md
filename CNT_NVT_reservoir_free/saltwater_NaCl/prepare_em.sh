#!/bin/bash
set -eo pipefail
export OMP_NUM_THREADS=2
gmx=/net/opt/gromacs/bookworm/single/cpu/2025.1/AVX2_256/bin/gmx
cd "$1/EM"
if [[ ! -s em.gro ]]; then
 "$gmx" grompp -f em.mdp -c ../out.gro -p ../topol.top -n ../index.ndx -o em.tpr >preprocess.log 2>&1
 "$gmx" mdrun -s em.tpr -deffnm em -ntmpi 1 -ntomp 2 >minimize.log 2>&1
fi
awk '/Maximum force +=/{ok=($4+0>0 && $4+0<1000)} END{exit !ok}' em.log
cd ../NVT_pme09
if [[ ! -s nvt.tpr ]]; then
 "$gmx" grompp -f nvt.mdp -c ../EM/em.gro -p ../topol.top -n ../index.ndx -o nvt.tpr -po nvt_mdout.mdp >preprocess.log 2>&1
fi
