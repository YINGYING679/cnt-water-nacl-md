"""One 10 ns fixed-size single-precision velocity-only TRR per task."""
from pathlib import Path
import numpy as np, csv,json,sys,os,fcntl
from scipy.constants import elementary_charge as e,Boltzmann as kb
from scipy.integrate import cumulative_trapezoid
out=Path(__file__).resolve().parent
root=out.parent
sys.path.insert(0,str(root/'gk10'))
from correlate import N,times,dt,acf
rows=list(csv.DictReader((root/'series_40.csv').open()))
def check(r):
    i,c=r['i'],r['nominal_M'].replace('.','p')
    d=root/f'cnt_{i}_{i}_NaCl_{c}M_periodic_8nm'
    meta=json.loads((d/'setup.json').read_text())
    w,m,n=[int(r[k]) for k in ('waters','pairs','atoms')]
    nc=int(i)*132
    assert (w,m,nc)==(meta['water_molecules'],meta['NaCl_pairs'],meta['carbon_atoms'])
    p=d/'NVT_pme09'
    assert [a[10:15].strip() for a in (p/'nvt.gro').read_text().splitlines()[2:-1]]==['C']*nc+['OW','HW1','HW2']*w+['Na']*m+['Cl']*m
    f=p/'nvt.trr'
    fmt=np.dtype([('h','>i4',21),('box','>f4',9),('v','>f4',(n,3))])
    assert f.stat().st_size==int(r['trr_bytes'])==fmt.itemsize*(10*N+1)
    def read(fp,start,k):
        a=np.fromfile(fp,fmt,k)
        h=a['h']
        assert len(a)==k and (h[:,0]==1993).all() and (h[:,14]==12*n).all() and (h[:,16]==n).all()
        assert np.array_equal(h[:,17],2*np.arange(start,start+k))
        assert np.allclose(h[:,19].view('>f4'),np.arange(start,start+k)*dt,atol=.002,rtol=0)
        assert np.allclose(a['box'][:,::4],meta['box_nm'],atol=.0001)
        return a['v'][:,nc:,2]
    with f.open('rb') as fp:
        read(fp,0,1);fp.seek(-fmt.itemsize,2);read(fp,10*N,1)
    return out/f'i{i}_{c}M',f,fmt,read,w,m,meta
def run(idx,limit=10):
    r=rows[idx]
    d,f,fmt,read,w,m,meta=check(r)
    d.mkdir(exist_ok=True)
    lock=(d/'work.lock').open('w')
    fcntl.flock(lock,fcntl.LOCK_EX)
    # Reuse one buffer: previous Na, Cl and part views can otherwise retain a full block.
    x=np.empty((N,w+2*m),dtype="f4")
    for b in range(limit):
        result=d/f'block{b}.npz'
        if result.exists(): continue
        with f.open('rb') as fp:
            fp.seek(fmt.itemsize*N*b)
            for k in range(0,N,512):
                size=min(512,N-k)
                z=read(fp,b*N+k,size)
                part=x[k:k+size]
                part[:,:w]=(z[:,0:3*w:3].astype(float)*15.999+(z[:,1:3*w:3].astype(float)+z[:,2:3*w:3])*1.008)/18.015
                if m:part[:,w:]=z[:,3*w:]
        del part,z
        assert all(np.isfinite(x[j:j+1024]).all() for j in range(0,N,1024))
        def avg(v):
            # Weight by particles across batches, without changing time origins.
            return sum(acf(np.ascontiguousarray(v[:,j:j+24].T,dtype=float))*v[:,j:j+24].shape[1] for j in range(0,v.shape[1],24))/v.shape[1]
        a={'water':avg(x[:,:w])}
        if m:
            na=x[:,w:w+m].T;cl=x[:,w+m:].T
            current=na.sum(0,dtype=float)-cl.sum(0,dtype=float)
            a.update(Na=avg(na.T),Cl=avg(cl.T),current=acf(current[None,:]))
            del na,cl,current
        np.savez(d/'tmp.npz',**a)
        (d/'tmp.npz').replace(result)
        print(d.name,b+1,flush=True)
    if limit<10:return
    stats=[]
    for name in (['water','Na','Cl','current'] if m else ['water']):
        a=np.array([np.load(d/f'block{b}.npz')[name] for b in range(10)])
        ionic=name=='current'
        a*=e**2*1e6 if ionic else 100
        scale=1e-12/(meta['geometric_volume_nm3']*1e-27*kb*300) if ionic else 10
        integ=cumulative_trapezoid(a,dx=dt,axis=1,initial=0)*scale
        q=integ[:,(times>=10)&(times<=20)].mean(1)
        ac=a.mean(0)
        unit='S/m' if ionic else '1e-9 m2/s'
        header='lag_ps,'+('CACF_C2_m2_s-2,normalized,sigma_S_m,SEM' if ionic else 'VACF_A2_ps-2,normalized,D_1e-9_m2_s,SEM')
        np.savetxt(d/f'{name}.csv',np.c_[times,ac,ac/ac[0],integ.mean(0),integ.std(0,ddof=1)/np.sqrt(10)],header=header,delimiter=',',comments='',fmt='%.10g')
        stats.append([r['i'],r['nominal_M'],m,name,q.mean(),q.std(ddof=1)/np.sqrt(10),unit])
    with (d/'summary.tmp').open('w') as fp:
        writer=csv.writer(fp);writer.writerow(['i','nominal_M','pairs','observable','mean_10_20ps','SEM','unit']);writer.writerows(stats)
    (d/'summary.tmp').replace(d/'summary.csv')
if __name__=='__main__':
    if sys.argv[1]=='check':
        for r in rows:print(check(r)[0].name,flush=True)
    else:run(*map(int,sys.argv[1:]))
