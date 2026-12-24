#!/bin/bash
set -eo pipefail
base=$PWD
g=/net/opt/gromacs/bookworm/single/cpu/2025.1/AVX2_256/bin/gmx
for label in pure 0p2M 1M 2M 3M 4M 5M; do
 cd "$base/$label"
 tmp=$(mktemp -d)
 echo $label "$tmp"
 cp warm.tpr *.itp topol.top npt.mdp prod.mdp setup.json "$tmp/"
 cd "$tmp"
 "$g" mdrun -ntmpi 1 -ntomp 2 -deffnm warm -nsteps 100 -notunepme >warm_run 2>&1
 last=warm
 for stage in npt prod;do
  "$g" grompp -c "$last.gro" -t "$last.cpt" -f "$stage.mdp" -p topol.top -o "$stage.tpr" -po "${stage}_out.mdp" >"${stage}_prep" 2>&1
  "$g" mdrun -ntmpi 1 -ntomp 2 -deffnm "$stage" -nsteps 100 -notunepme >"${stage}_run" 2>&1
  last=$stage
 done
done
