from pathlib import Path
import json,re,subprocess
gmx='/net/opt/gromacs/bookworm/single/cpu/2025.1/AVX2_256/bin/gmx'
for i in [12,22,30,40]:
    p=Path(f'cnt_{i}_{i}_periodic_8nm')
    s=json.loads((p/'setup.json').read_text())
    w,c=s['water_molecules'],s['carbon_atoms']
    assert [a[10:15].strip() for a in (p/'EM/em.gro').read_text().splitlines()[2:-1]]==['C']*c+['OW','HW1','HW2']*w
    d=p/'NVT_GK_10ns'
    d.mkdir()
    (d/'nvt.mdp').write_text((p/'NVT_pme09/nvt.mdp').read_text()+'\nnstvout              = 2\n')
    with (d/'preprocess.log').open('w') as log:
        subprocess.run([gmx,'grompp','-f','nvt.mdp','-c','../EM/em.gro','-p','../topol.top','-n','../index.ndx','-o','nvt.tpr','-po','nvt_mdout.mdp'],cwd=d,stdout=log,stderr=log,check=True)
    t=subprocess.run([gmx,'dump','-s','nvt.tpr'],cwd=d,capture_output=True,check=True,text=True).stdout
    for key,v in dict(natoms=c+3*w,nstxout=0,nstfout=0,nstvout=2,nsteps=5000000,dt=.002,pcoupl='No',rcoulomb=.9,rvdw=.9).items():
        assert re.search(r'^\s*'+key+r'\s*=\s*'+re.escape(str(v))+r'\s*$',t,re.M),key
    assert re.search(r'ref-t:\s+300\s+300',t)
    print(i,w,c+3*w,(120+12*(c+3*w))*2500001)
