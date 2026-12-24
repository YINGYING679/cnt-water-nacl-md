"""3D bulk transport. Launch inside one production folder."""
from pathlib import Path
import numpy as np, json,csv,fcntl
from scipy.constants import elementary_charge as e,Boltzmann as kb
from scipy.fft import rfft,irfft,next_fast_len
from scipy.integrate import cumulative_trapezoid
N=50000
dt=.020
K=2501
t=np.arange(K)*dt
labels=['pure','0p2M','1M','2M','3M','4M','5M']
def corr(x):
    # x is time x particles x directions. Linear, unbiased, mean over all 3 directions.
    n=next_fast_len(N+K)
    f=np.zeros(n//2+1)
    direct=np.zeros(3)
    for j in range(0,x.shape[1],16):
        v=np.ascontiguousarray(x[:,j:j+16].transpose(1,2,0),dtype=float).reshape(-1,N)
        fft=rfft(v,n=n,workers=2)
        f+=(abs(fft)**2).sum(0)
        for ii,k in enumerate([0,5,500]):
            direct[ii]+=np.einsum('ij,ij->',v[:,:N-k],v[:,k:])/(N-k)
    a=irfft(f,n=n)[:K]/(N-np.arange(K))
    assert np.allclose(a[[0,5,500]],direct,atol=1e-8)
    return a/(3*x.shape[1])
def parse():
    setup=json.loads(Path('setup.json').read_text())
    w,m,n=(setup[k] for k in ['waters','pairs','atoms'])
    assert [r[10:15].strip() for r in Path('prod.gro').read_text().splitlines()[2:-1]]==['OW','HW1','HW2']*w+['Na']*m+['Cl']*m
    fmt=np.dtype([('h','>i4',21),('box','>f4',(3,3)),('v','>f4',(n,3))])
    return setup,w,m,fmt
def read(fp,fmt,start,count,L,w,m):
    r=np.fromfile(fp,fmt,count)
    h=r['h']; steps=np.arange(start,start+count)
    assert len(r)==count and (h[:,0]==1993).all() and (h[:,14]==12*(w*3+m*2)).all()
    assert (h[:,16]==w*3+m*2).all() and np.array_equal(h[:,17],steps*10)
    assert np.allclose(h[:,19].view('>f4'),steps*dt,rtol=0,atol=.002)
    assert np.allclose(r['box'],L*np.eye(3),atol=1e-5)
    v=r['v']
    z=np.empty((count,w+2*m,3),'f4')
    z[:,:w]=(v[:,0:3*w:3].astype(float)*15.999+(v[:,1:3*w:3].astype(float)+v[:,2:3*w:3])*1.008)/18.015
    if m:z[:,w:]=v[:,3*w:]
    assert np.isfinite(z).all()
    return z
def main():
    s,w,m,fmt=parse()
    tr=Path('prod.trr')
    assert tr.stat().st_size==fmt.itemsize*(10*N+1)
    out=Path('analysis');out.mkdir(exist_ok=True)
    with tr.open('rb') as fp:
        L=float(np.fromfile(fp,fmt,1)['box'][0,0,0])
        V=L**3
        assert 3.8<L<5
        fp.seek(10*N*fmt.itemsize);read(fp,fmt,10*N,1,L,w,m)
        x=np.empty((N,w+2*m,3),dtype='f4')
        for b in range(10):
            file=out/f'block{b}.npz'
            if file.exists():continue
            fp.seek(b*N*fmt.itemsize)
            for k in range(0,N,256):
                x[k:k+256]=read(fp,fmt,b*N+k,min(256,N-k),L,w,m)
            a={'water':corr(x[:,:w])}
            if m:
                na=x[:,w:w+m];cl=x[:,w+m:]
                current=na.sum(1,dtype=float)-cl.sum(1,dtype=float)
                a.update(Na=corr(na),Cl=corr(cl),current=corr(current[:,None,:]))
            np.savez(out/'tmp.npz',**a)
            (out/'tmp.npz').replace(file)
            print('Block',b+1,flush=True)
    row=[s['label'],w,m,L,w/(.602214076*V),m/(.602214076*V)]
    stats=[]
    for name in ['water','Na','Cl','current']:
        if not m and name!='water':row.extend(['','']);continue
        c=np.array([np.load(out/f'block{b}.npz')[name] for b in range(10)])
        ionic=name=='current'
        c*=e**2*1e6 if ionic else 100
        scale=1e-12/(V*1e-27*kb*300) if ionic else 10
        integ=cumulative_trapezoid(c,dx=dt,axis=1,initial=0)*scale
        q=integ[:,(t>=10)&(t<=20)].mean(1)
        row.extend([q.mean(),q.std(ddof=1)/np.sqrt(10)])
        stats.append(q)
        ac=c.mean(0)
        head='lag_ps,'+('CACF_C2_m2_s-2,normalized,sigma_S_m,SEM' if ionic else 'VACF_A2_ps-2,normalized,D_1e-9_m2_s,SEM')
        np.savetxt(out/f'{name}.csv',np.c_[t,ac,ac/ac[0],integ.mean(0),integ.std(0,ddof=1)/np.sqrt(10)],header=head,comments='',delimiter=',')
    np.savetxt(out/'block_values.csv',np.array(stats).T,header='Dw,DNa,DCl,sigma' if m else 'Dw',comments='',delimiter=',')
    header='label,waters,pairs,L_nm,Cw_M,Csalt_M,Dw,SEM_w,DNa,SEM_Na,DCl,SEM_Cl,sigma_S_m,SEM_sigma'.split(',')
    with (out/'summary.tmp').open('w') as f:
        writer=csv.writer(f);writer.writerows([header,row])
    (out/'summary.tmp').replace(out/'summary.csv')
    root=Path.cwd().parent
    with (root/'collect.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        with (root/'bulk.tmp').open('w') as f:
            wr=csv.writer(f);wr.writerow(header)
            for label in labels:
                p=root/label/'analysis/summary.csv'
                if p.exists():wr.writerow(list(csv.reader(p.open()))[1])
        (root/'bulk.tmp').replace(root/'bulk_GK.csv')
if __name__=='__main__':main()
