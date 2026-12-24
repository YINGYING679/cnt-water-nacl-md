from pathlib import Path
import csv,numpy as np
from scipy.integrate import cumulative_trapezoid
root=Path(__file__).resolve().parents[1]
rows=[]
for i in [10,12,22,30,40]:
 for c in ['pure','0p2M','1M','2M','3M','4M','5M']:
  for k in ['water','Na','Cl']:
   if c=='pure':
    if k!='water':continue
    f=root/f'pure_water/cnt_{i}_{i}_periodic_8nm/NVT_GK_10ns/analysis/water_vacf.csv'
   else:
    f=root/'saltwater_NaCl'/ (f'gk10/{c}_{k}.csv' if i==10 else f'gk{40 if i==40 else 18}/i{i}_{c}/{k}.csv')
   if not f.exists():continue
   t,a,y=np.loadtxt(f,delimiter=',',skiprows=1,usecols=(0,1,3),max_rows=5001).T
   def val(step):
    u=t[::step];v=cumulative_trapezoid(a[::step],u,initial=0)*10
    return v[u>=10].mean()
   x,z=val(1),val(5)
   assert abs(x-y[2500:].mean())<1e-6
   rows.append([i,c,k,x,z,100*(z/x-1)])
with Path(__file__).with_name('CNT_vacf_grid.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['i','label','species','D4','D20_all_origins','pct_change']);w.writerows(rows)
for k in ['water','Na','Cl']:
 r=[x for x in rows if x[2]==k];print(len(r),max(r,key=lambda x:abs(x[-1])))
