from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.cm import ScalarMappable
from matplotlib.ticker import LogLocator, FuncFormatter, NullFormatter
import csv
root=Path(__file__).parent
tags=['0p2M','1M','2M','3M','4M','5M']
mpl.rcParams.update({'font.family':'DejaVu Serif','mathtext.fontset':'dejavuserif','pdf.fonttype':42,'font.size':10,'axes.linewidth':.85})
colors=plt.cm.viridis(np.linspace(.1,.94,6))
def plot(names,stem):
    ions='current' in names
    idx=range(3,6) if ions else range(6)
    fig,ax=plt.subplots(3,2,figsize=(8.5,7.2),sharex=True)
    fig.subplots_adjust(left=.124,right=.865,top=.88,bottom=.11,hspace=.09,wspace=.31)
    for j,name in enumerate(names):
        cur=name=='current'
        symbol={'water':'w','Cl':'-','Na':'+','current':'J'}[name]
        label=r'C_z^{JJ}' if cur else r'C_{'+symbol+r',z}^{vv}'
        for i in idx:
            if name=='Na' and i<3:continue
            t,c,n,y,err=np.loadtxt(root/f'{tags[i]}_{name}.csv',skiprows=1,delimiter=',').T
            for k,vals in enumerate([c*1e32 if cur else c,n,y]):
                ax[k,j].plot(t[1:],vals[1:],lw=1.15,color=colors[i],rasterized=False)
        for k,a in enumerate(ax[:,j]):
            a.set_xscale('log')
            a.set_xlim(.004,50)
            a.tick_params(which='both',direction='in',right=True,top=True)
            a.xaxis.set_major_locator(LogLocator(base=10,numticks=7))
            a.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: {0.1: r"$10^{-1}$", 10.: r"$10^{1}$"}.get(round(x, 8), "")))
            a.xaxis.set_minor_formatter(NullFormatter())
            a.text(.95,.86,'('+chr(97+2*k+j)+')',transform=a.transAxes,ha='right',bbox=dict(facecolor='white',edgecolor='none',pad=.3))
            if k<2:a.axhline(0,color='.25',lw=.6,ls='--')
            else:a.axvspan(10,20,color='#dedede',alpha=.55,zorder=-2)
        ax[0,j].set_title({'water':'Water COM VACF','Cl':'Cl⁻ VACF','Na':'Na⁺ VACF','current':'Ionic CACF'}[name],fontsize=12)
        ax[0,j].set_ylabel('$'+label+r'(t)$ '+(r'[$10^{-32}$ C$^2$ m$^2$ s$^{-2}$]' if cur else r'[$\mathrm{\AA}^2$ ps$^{-2}$]'))
        ax[1,j].set_ylabel('$'+label+'(t)/'+label+'(0)$')
        ax[2,j].set_ylabel(r'$\sigma_z^{\mathrm{GK}}(t)$ [S m$^{-1}$]' if cur else '$D_{'+symbol+r',z}(t)$ [$10^{-9}$ m$^2$ s$^{-1}$]')
        ax[2,j].set_xlabel('Time [ps]')
    cmap=ListedColormap(colors[list(idx)])
    bar=fig.colorbar(ScalarMappable(norm=BoundaryNorm(np.arange(len(idx)+1),len(idx)),cmap=cmap),cax=fig.add_axes([.894,.34,.018,.34]),ticks=np.arange(len(idx))+.5)
    bar.ax.set_yticklabels([tags[i][:-1].replace('p','.') for i in idx])
    bar.set_label('Nominal reservoir NaCl [M]')
    fig.suptitle('CNT(10,10)   /   Axial Green–Kubo analysis   /   300 K',y=.975,fontsize=13)
    fig.text(.49,.024,'Grey band: 10–20 ps diagnostic window.  '+('Only 1–2 ion pairs per tube.' if ions else 'Na⁺ only present at 3–5 M.'),ha='center',fontsize=9)
    for ext in ['png','pdf']:fig.savefig(root/f'{stem}.{ext}',dpi=320)
    plt.close(fig)
plot(['Cl','current'],'Cl_CACF')
plot(['water','Na'],'water_Na')
rows=[]
for tag in tags:
    with (root/f'{tag}_windows.csv').open() as f:
        r=csv.DictReader(f);rows.extend(r)
with (root/'windows.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=r.fieldnames); w.writeheader();w.writerows(rows)
