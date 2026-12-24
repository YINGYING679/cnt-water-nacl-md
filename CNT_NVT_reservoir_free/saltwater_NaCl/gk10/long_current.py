"""Check whether short time conductivity persists to 200 ps."""
from correlate import *
import correlate as mod
mod.K=50001
t=np.arange(mod.K)*dt
for tag,m in [('3M',1),('4M',2),('5M',2)]:
 v=np.load(out/(tag+'.npy'),mmap_mode='r')
 meta=json.loads(next(Path('.').glob('cnt_10_10_NaCl_'+tag+'_*/setup.json')).read_text())
 current=np.array(v[:,-2*m:],dtype=float)@np.repeat([1.,-1.],m)
 a=np.array([acf(x[None,:]) for x in current.reshape(10,N)])*e**2*1e6
 sigma=cumulative_trapezoid(a,dx=dt,initial=0,axis=1)*1e-12/(meta['geometric_volume_nm3']*1e-27*kb*300)
 assert np.allclose(np.loadtxt(out/f'{tag}_current.csv',skiprows=1,delimiter=',')[:,3],sigma.mean(0)[:12501])
 np.savetxt(out/f'{tag}_long.csv',np.c_[t,a.mean(0),sigma.mean(0),sigma.std(0,ddof=1)/np.sqrt(10)],header='time_ps,CACF_C2_m2_s-2,sigma_S_m,SEM_S_m',fmt='%.10g',delimiter=',',comments='')
 for lo,hi in [(10,20),(20,40),(50,100),(100,200)]:
    z=sigma[:,(t>=lo)&(t<=hi)].mean(1)
    print(tag,lo,hi,z.mean(),z.std(ddof=1)/np.sqrt(10),sep=',',flush=True)
