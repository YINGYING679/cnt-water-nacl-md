#!/bin/bash
set -eo pipefail
cd "$1"
g=/net/opt/gromacs/bookworm/single/cpu/2025.1/AVX2_256/bin/gmx
"$g" grompp -f em.mdp -po em_out.mdp -c start.gro -p topol.top -o em.tpr >em_prep.log 2>&1
"$g" mdrun -ntmpi 1 -ntomp 2 -deffnm em >min.log 2>&1
awk '/Maximum force +=/{ok=$4>0 && $4<1000} END{exit !ok}' em.log
"$g" grompp -f warm.mdp -po warm_out.mdp -c em.gro -p topol.top -o warm.tpr >warm_prep.log 2>&1
