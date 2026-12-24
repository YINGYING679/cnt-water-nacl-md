from pathlib import Path
import numpy as np
import sys
from scipy.integrate import cumulative_trapezoid
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'saltwater_NaCl/gk10'))
from correlate import acf, N, dt, times

import json
setup=json.loads(Path('../setup.json').read_text())
nc=setup['carbon_atoms']
nw=setup['water_molecules']
nat=nc+3*nw
fmt=np.dtype([('h','>i4',21),('box','>f4',9),('v','>f4',(nat,3))])
def read(fp,start,n):
    r=np.fromfile(fp,fmt,n)
    h=r['h']
    assert len(r)==n and (h[:,0]==1993).all() and (h[:,14]==12*nat).all() and (h[:,16]==nat).all()
    assert np.array_equal(h[:,17],2*np.arange(start,start+n))
    z=r['v'][:,nc:,2].reshape(n,nw,3)
    return ((z*[15.999,1.008,1.008]).sum(2)/18.015).astype('f4')

def analyze():
    lines=Path('nvt.gro').read_text().splitlines()
    assert [r[10:15].strip() for r in lines[2:-1]]==['C']*nc+['OW','HW1','HW2']*nw
    assert Path('nvt.trr').stat().st_size==fmt.itemsize*(10*N+1)
    out=Path('analysis')
    msd=np.loadtxt(out/'diffusion_blocks.csv',skiprows=1,delimiter=',')
    assert msd.shape[0]==10 and np.allclose(msd[:,0],np.arange(10))
    x=np.empty((N,nw),dtype=np.float32)
    curves=[]
    with open('nvt.trr','rb') as fp:
        for b in range(10):
            for i in range(0,N,256):
                n=min(N-i,256)
                x[i:i+n]=read(fp,b*N+i,n)
            corr=sum(acf(np.ascontiguousarray(x[:,j:j+24].T,dtype=float))*min(24,nw-j) for j in range(0,nw,24))/nw
            curves.append(corr*100)
            print('Block',b+1,flush=True)
        read(fp,10*N,1)
    c=np.array(curves)
    D=cumulative_trapezoid(c,dx=dt,axis=1,initial=0)*10
    gk=D[:,(times>=10)&(times<=20)].mean(1)
    vals=np.stack([msd[:,2],gk,gk-msd[:,2]],axis=1)
    assert np.isfinite(vals).all()
    sem=lambda a:a.std(axis=0,ddof=1)/np.sqrt(10)
    np.savetxt(out/'water_vacf.csv',np.c_[times,c.mean(0),c.mean(0)/c.mean(0)[0],D.mean(0),sem(D)],delimiter=',',comments='',header='lag_ps,VACF_A2_ps-2,normalized,D_1e-9_m2_s,SEM')
    np.savetxt(out/'paired_blocks.csv',np.c_[msd[:,:2],vals],delimiter=',',comments='',header='from_ns,to_ns,MSD,GK,GK_minus_MSD')
    with open(out/'MSD_vs_GK.csv','w') as f:
        print('method,D_1e-9_m2_s,block_SEM',file=f)
        for label,y,s in zip(['MSD','GK_10_20ps','GK_minus_MSD'],vals.mean(0),sem(vals)):
            print(label,y,s,sep=',',file=f)
    import matplotlib as mpl
    mpl.use('Agg')
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(1,2,figsize=(8,3.4),layout='constrained')
    for ax,y,label in zip(axs,[c,D],['Water VACF [Å² ps⁻²]','Axial D [10⁻⁹ m²/s]']):
        ax.semilogx(times[1:],y.mean(0)[1:],color='#147278')
        ax.fill_between(times[1:],(y.mean(0)-sem(y))[1:],(y.mean(0)+sem(y))[1:],alpha=.2)
        ax.set(xlabel='Time [ps]',ylabel=label,xlim=(.004,50))
        ax.set_xticks([.1,10],['$10^{-1}$','$10^{1}$'])
        ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    axs[1].axvspan(10,20,color='gray',alpha=.15)
    axs[1].axhline(vals[:,0].mean(),ls='--',color='darkorange',label='MSD')
    axs[1].legend()
    fig.savefig(out/'water_GK.pdf')
if __name__=='__main__':analyze()
