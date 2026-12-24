from pathlib import Path
import numpy as np,json
from scipy.spatial import cKDTree
source=Path('../saltwater_NaCl/cnt_10_10_NaCl_5M_periodic_8nm')
top=(source/'topol.top').read_text().split('[ nonbond_params ]')[0].split('[ defaults ]')[1]
top='[ defaults ]'+''.join(l for l in top.splitlines(keepends=True) if not l.strip().startswith('C '))
top+='[ moleculetype ]'+(source/'topol.top').read_text().split('[ moleculetype ]',1)[1].split('#include')[0]+'#include "spce.itp"\n'
common="""cutoff-scheme = Verlet
constraints = hbonds
pbc = xyz
coulombtype = PME
rcoulomb = 0.9
fourierspacing = 0.1
pme-order = 4
vdw-type = Cut-off
vdw-modifier = Potential-shift-Verlet
rvdw = 0.9
DispCorr = no
"""
dyn="""integrator = md
dt = 0.002
tcoupl = v-rescale
tc-grps = System
tau-t = 0.5
ref-t = 300
comm-mode = Linear
nstcomm = 100
nstcalcenergy = 100
nstenergy = 500
nstlog = 5000
nstxout-compressed = 500
nstxout = 0
nstfout = 0
"""
pool=Path('pool.gro').read_text().splitlines()
xyz=np.array([l[20:44].split() for l in pool[2:-1]],float).reshape(-1,3,3)
L=float(pool[-1].split()[0])
pairs=cKDTree(xyz[:,0]%L,boxsize=L).query_ball_tree(cKDTree(xyz[:,0]%L,boxsize=L),.34)
cases=[('pure',3000,0),('0p2M',2950,11),('1M',2862,55),('2M',2752,110),('3M',2642,165),('4M',2532,220),('5M',2424,274)]
for i,(label,w,n) in enumerate(cases):
 d=Path(label);d.mkdir()
 seed=241220+i
 rng=np.random.default_rng(seed)
 chosen=[];blocked=set()
 for j in rng.permutation(len(xyz)):
  if len(chosen)==2*n:break
  if j not in blocked:
   chosen.append(j);blocked.update(pairs[j])
 assert len(chosen)==2*n
 rng.shuffle(chosen)
 waters=rng.choice(np.setdiff1d(np.arange(len(xyz)),chosen),w,replace=False)
 lines=[]
 def add(res,name,atom,pos):
  lines.append(f'{res:5d}{name:<5}{atom:>5}{len(lines)+1:5d}'+''.join(f'{v:8.3f}' for v in pos))
 for j,q in enumerate(xyz[waters],1):
  for atom,x in zip(['OW','HW1','HW2'],q):add(j,'SOL',atom,x)
 for j,id in enumerate(chosen):
  name='Na' if j<n else 'Cl'
  add(w+j+1,name,name,xyz[id,0])
 (d/'start.gro').write_text('\n'.join(['Bulk '+label,str(len(lines)),*lines,pool[-1]])+'\n')
 (d/'topol.top').write_text(top+f'\n[ system ]\nBulk {label}\n[ molecules ]\nSOL {w}\n'+(f'Na {n}\nCl {n}\n' if n else ''))
 (d/'spce.itp').write_bytes((source/'spce.itp').read_bytes())
 (d/'setup.json').write_text(json.dumps(dict(label=label,waters=w,pairs=n,seed=seed,atoms=3*w+2*n),indent=2))
 (d/'em.mdp').write_text(common+'integrator = steep\nnsteps = 100000\nemtol = 1000\nemstep = 0.01\n')
 (d/'warm.mdp').write_text(common+dyn+f'nsteps = 250000\ncontinuation = no\ngen-vel = yes\ngen-temp = 300\ngen-seed = {seed}\npcoupl = no\n')
 (d/'npt.mdp').write_text(common+dyn+'nsteps = 500000\ncontinuation = yes\npcoupl = C-rescale\npcoupltype = isotropic\ntau-p = 2.0\nref-p = 1\ncompressibility = 4.5e-5\n')
 (d/'prod.mdp').write_text(common+dyn+'nsteps = 5000000\ncontinuation = yes\npcoupl = no\nnstvout = 10\n')
