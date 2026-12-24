import re, json,subprocess,csv
from pathlib import Path
gmx='/net/opt/gromacs/bookworm/single/cpu/2025.1/AVX2_256/bin/gmx'
rows=[]
for i in [12,22,30]:
 for c in ['0p2','1','2','3','4','5']:
    d=Path(f'cnt_{i}_{i}_NaCl_{c}M_periodic_8nm')
    s=json.loads((d/'setup.json').read_text())
    w,m=s['water_molecules'],s['NaCl_pairs']
    assert s['carbon_atoms']==132*i and s['initial_min_inter_half_heavy_atom_distance_nm']>=.222
    assert (d/'analyze.py').is_file()
    assert s['reference'].endswith('seed18' if (i,c)==(22,'3') else 'seed17')
    gro=(d/'EM/em.gro').read_text().splitlines()
    n=132*i+3*w+2*m
    assert int(gro[1])==n and [a[10:15].strip() for a in gro[2:-1]]==['C']*(132*i)+['OW','HW1','HW2']*w+['Na']*m+['Cl']*m
    force=float(re.search(r'Maximum force\s*=\s*(\S+)',(d/'EM/em.log').read_text())[1])
    assert 0<force<1000
    p=subprocess.run([gmx,'dump','-s',str(d/'NVT_pme09/nvt.tpr')],capture_output=True,check=True,text=True).stdout
    for key,v in [('nsteps','5000000'),('nstvout','2'),('dt','0.002'),('rcoulomb','0.9'),('rvdw','0.9'),('pcoupl','No'),('nstxout-compressed','1000'),('natoms',str(n))]:
        assert re.search(r'^\s*'+key+r'\s*=\s*'+re.escape(v)+r'\s*$',p,re.M),(d,key)
    assert re.search(r'ref-t:\s+300\s+300',p)
    rows.append([len(rows),i,c.replace('p','.'),w,m,n,force,(120+12*n)*2500001,s['reference'],*s['initial_snapshot_times_ps']])
with open('series_12_22_30.csv','w') as f:
 writer=csv.writer(f)
 writer.writerow('array_index,i,nominal_M,waters,pairs,atoms,Fmax,trr_bytes,source,t1_ps,t2_ps'.split(','))
 writer.writerows(rows)
print(len(rows),max(r[6] for r in rows),sum(r[7] for r in rows))
