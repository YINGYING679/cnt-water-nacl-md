"""Axial VACF and ionic CACF. Run from saltwater_NaCl after extracting z velocities."""
import numpy as np, json,sys
from scipy.constants import elementary_charge as e,Boltzmann as kb
from scipy.fft import rfft,irfft,next_fast_len
from scipy.integrate import cumulative_trapezoid
from pathlib import Path
out=Path('gk10')
dt=.004
N=250000
K=12501
times=np.arange(K)*dt
def acf(x):
    # Zero pad for linear correlation up to K-1; average over particles, not their summed velocity.
    size=next_fast_len(N+K)
    f=np.zeros(size//2+1)
    for i in range(0,len(x),12):
        y=rfft(x[i:i+12],n=size,workers=2)
        f+=(y.real**2+y.imag**2).sum(0)
    a=irfft(f,n=size)[:K]/(N-np.arange(K))/len(x)
    for k in (0,25,2500):
        assert np.isclose(a[k],np.einsum('ij,ij->',x[:,:N-k],x[:,k:])/(N-k)/len(x),atol=1e-12)
    return a
def run(tag):
    meta=json.loads(next(Path('.').glob('cnt_10_10_NaCl_'+tag+'_*/setup.json')).read_text())
    v=np.load(out/(tag+'.npy'),mmap_mode='r')
    m,w=meta['NaCl_pairs'],meta['water_molecules']
    assert v.shape==(10*N,w+2*m)
    data={}
    for i in range(10):
        x=np.ascontiguousarray(v[i*N:(i+1)*N].T,dtype=float)
        assert np.isfinite(x).all()
        groups={'water':x[:w]}
        if m:
            na=x[w:w+m];cl=x[w+m:]
            groups.update(Na=na,Cl=cl,current=(na.sum(0)-cl.sum(0))[None,:])
        for name,group in groups.items():
            data.setdefault(name,[]).append(acf(group))
        print(tag,i+1,flush=True)
    np.savez_compressed(out/(tag+'_blocks.npz'),**data)
    for name,c in data.items():
        current=name=='current'
        # Convert (nm/ps)^2 to (angstrom/ps)^2 or (C m/s)^2.
        a=np.array(c)*(e**2*1e6 if current else 100)
        factor=1e-12/(meta['geometric_volume_nm3']*1e-27*kb*300) if current else 10
        integ=cumulative_trapezoid(a,dx=dt,axis=1,initial=0)*factor
        ac=a.mean(0)
        hdr='time_ps,'+('CACF_C2_m2_s-2,normalized,sigma_S_m,SEM_S_m' if current else 'VACF_A2_ps-2,normalized,D_1e-9_m2_s,SEM_1e-9_m2_s')
        np.savetxt(out/f'{tag}_{name}.csv',np.c_[times,ac,ac/ac[0],integ.mean(0),integ.std(0,ddof=1)/np.sqrt(10)],delimiter=',',header=hdr,comments='',fmt='%.10g')
        with (out/f'{tag}_windows.csv').open('w' if name=='water' else 'a') as h:
            if name=='water':print('nominal_M,pairs,observable,from_ps,to_ps,mean,block_SEM,unit',file=h)
            for lo,hi in [(2,5),(5,10),(10,20),(20,40)]:
                q=integ[:,(times>=lo)&(times<=hi)].mean(1)
                print(tag[:-1].replace('p','.'),m,name,lo,hi,q.mean(),q.std(ddof=1)/np.sqrt(10),'S/m' if current else '1e-9 m2/s',sep=',',file=h)
if __name__=='__main__':
    for t in sys.argv[1:]:run(t)
