from pathlib import Path
import numpy as np,csv,json
from scipy.constants import elementary_charge as e,Boltzmann as kb
from scipy.fft import rfft,irfft
from scipy.integrate import cumulative_trapezoid
base=Path('../saltwater_NaCl')
def integrate(a,dt):
 y=cumulative_trapezoid(a,dx=dt,axis=-1,initial=0)
 return y[:,round(10/dt):round(20/dt)+1].mean(1)
def corr(x):
 n=len(x);k=2501
 f=rfft(x.T.astype(float),n=54000)
 return irfft((abs(f)**2).mean(0),n=54000)[:k]/(n-np.arange(k))
with open('CNT10_sampling.csv','w') as fp:
 wr=csv.writer(fp);wr.writerow(['nominal_M','observable','mean4fs','mean20fs','change_pct','paired_SEM_delta','mean20fs_all5phases'])
 for tag in ['5M','4M','3M','2M','1M','0p2M']:
  m=json.loads(next(base.glob('cnt_10_10_NaCl_'+tag+'_*/setup.json')).read_text())
  n=m['NaCl_pairs'];w=m['water_molecules']
  v=np.load(base/'gk10'/(tag+'.npy'),mmap_mode='r')
  raw=np.load(base/'gk10'/(tag+'_blocks.npz'))
  groups={}
  for i in range(10):
   x=v[i*250000:(i+1)*250000:5].astype(float)
   z={'water':x[:,:w]}
   if n:
    a=x[:,w:w+n];b=x[:,w+n:]
    z.update(Na=a,Cl=b,current=(a.sum(1)-b.sum(1))[:,None])
   for key,val in z.items():groups.setdefault(key,[]).append(corr(val))
  for k,y in groups.items():
   factor=e**2*1e-6/(m['geometric_volume_nm3']*1e-27*kb*300) if k=='current' else 1000
   old=integrate(raw[k],.004)*factor
   new=integrate(y,.020)*factor
   wr.writerow([tag,k,old.mean(),new.mean(),100*(new.mean()/old.mean()-1),(new-old).std(ddof=1)/np.sqrt(10),integrate(raw[k][:,::5],.020).mean()*factor])
  fp.flush()
