import numpy as np,csv,json
from pathlib import Path
from scipy.constants import elementary_charge as e,Boltzmann as kb
from scipy.integrate import cumulative_trapezoid
from scipy.stats import t
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
p=np.loadtxt('../pure_water/pure_water_GK_MSD_10ns.csv',delimiter=',',skiprows=1)
print(np.c_[p[:,0],p[:,5]/p[:,1]*100,p[:,5]-t.ppf(.975,9)*p[:,6],p[:,5]+t.ppf(.975,9)*p[:,6]])
def integ(a):
 return cumulative_trapezoid(a,dx=.004,initial=0,axis=-1)[:,2500:5001].mean(1)
def pair(a):return [a.mean(),a.std(ddof=1)/np.sqrt(10)]
rows=[]
for i in [10,12,22,30]:
 for c in [.2,1,2,3,4,5]:
  tag=str(c).replace('.','p')+'M'
  meta=json.loads(Path(f'cnt_{i}_{i}_NaCl_{tag}_periodic_8nm/setup.json').read_text())
  n=meta['NaCl_pairs']; V=meta['geometric_volume_nm3']
  if not n:continue
  if i==10:
   data=dict(np.load(f'gk10/{tag}_blocks.npz'))
  else:
   files=[dict(np.load(f'gk18/i{i}_{tag}/block{b}.npz')) for b in range(10)]
   data={s:np.array([a[s] for a in files]) for s in files[0]}
  na,cl,j=[integ(data[s]) for s in ['Na','Cl','current']]
  k=e**2*1e-6/(V*1e-27*kb*300)
  ne=k*n*(na+cl);sig=k*j
  rows.append([i,c,n,n/(.602214076*V),*pair(na*1000),*pair(cl*1000),*pair((cl-na)*1000),*pair(sig),*pair(ne),*pair(sig-ne),sig.mean()/ne.mean()])
with open('transport_compare.csv','w') as f:
 w=csv.writer(f);w.writerow('i nominal_M pairs full_tube_M DNa SEM_Na DCl SEM_Cl DCl_minus_DNa SEM_diff sigma_GK SEM_GK sigma_NE SEM_NE sigma_cross SEM_cross GK_over_NE'.split());w.writerows(rows)
r=np.array(rows)
print(r[:,[0,1,3,10,12,14,15,16]].round(3))
fig,axs=plt.subplots(2,2,figsize=(10,7.3),layout='constrained')
a,b,c,d=axs.flat
for ax in axs.flat:
 ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',color='.92');ax.set_axisbelow(True)
for j,col,label in [(1,'#3660a0','MSD'),(3,'#c0441e','VACF–GK')]:
 a.errorbar(p[:,0]+(j-2)*.24,p[:,j],p[:,j+1],fmt='o',label=label,c=col,capsize=3)
a.set(xticks=p[:,0],xlabel='CNT index i',ylabel='D$_z$ (10⁻⁹ m²/s)',title='a   Pure water • same trajectories')
b.set(title='b   CNT(30,30) • 5 M reservoir',xlabel='Lag time (ps)',ylabel='Normalized correlation',xlim=(0,.45))
b.axhline(0,color='.45',lw=.8)
for s,col,l in [('Na','#2545ae','Na⁺ VACF'),('Cl','#007955','Cl⁻ VACF'),('current','#983e85','Ionic CACF')]:
 x,y=np.loadtxt(f'gk18/i30_5M/{s}.csv',delimiter=',',skiprows=1,usecols=(0,2),max_rows=120).T
 b.plot(x,y,c=col,label=l)
q=r[r[:,0]==30]
for j,col,l in [(4,'#2545ae','Na⁺'),(6,'#007955','Cl⁻')]:
 c.errorbar(q[:,1],q[:,j],q[:,j+1],fmt='o-',c=col,label=l,capsize=3)
c.set(title='c   CNT(30,30) • self-diffusion',ylabel='D$_z$ (10⁻⁹ m²/s)')
for j,col,l in [(10,'#983e85','Collective GK'),(12,'#626877','Self terms only (NE)')]:
 d.errorbar(q[:,1],q[:,j],q[:,j+1],fmt='o-' if j==10 else 's--',c=col,label=l,capsize=3)
d.set(title='d   CNT(30,30) • conductivity',ylabel='σ$_z$ (S/m)')
for ax in [c,d]:ax.set(xlabel='Nominal reservoir NaCl (M)',xticks=q[:,1])
for ax in axs.flat:ax.legend(frameon=False,fontsize=9)
fig.suptitle('Axial transport at 300 K   |   GK window 10–20 ps   |   Error bars ±1 block SEM',fontsize=12)
for ext in ['pdf','png']:fig.savefig('transport_compare.'+ext,dpi=240)
