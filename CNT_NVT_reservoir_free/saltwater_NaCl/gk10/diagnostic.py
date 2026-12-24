from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
root=Path(__file__).parent
fig,axs=plt.subplots(1,3,figsize=(10,3.55),sharey=True)
for ax,tag,col in zip(axs,['3M','4M','5M'],['#35558a','#008171','#957309']):
    t,c,y,s=np.loadtxt(root/f'{tag}_long.csv',delimiter=',',skiprows=1).T
    ax.axvspan(10,20,color='#ececec')
    ax.fill_between(t,y-s,y+s,color=col,alpha=.19,lw=0)
    ax.plot(t,y,color=col,lw=1.2)
    ax.set(xlim=(2,200),ylim=(0,2.4),xlabel='Lag time (ps)',title=tag[0]+' M'+('  /  1 pair' if tag=='3M' else '  /  2 pairs'))
    ax.grid(axis='y',color='.90')
    ax.spines[['top','right']].set_visible(False)
axs[0].set_ylabel('Running conductivity (S/m)')
fig.subplots_adjust(left=.085,right=.974,bottom=.245,top=.77,wspace=.16)
fig.suptitle('CNT(10,10)    |    Axial conductivity from ionic current correlations',y=.99)
fig.text(.5,.045,'Shading shows ±1 block SEM across ten 1 ns blocks. Grey marks 10–20 ps for comparison.',ha='center',fontsize=9)
for ext in ['png','pdf']:fig.savefig(root/f'conductivity_200ps.{ext}',dpi=300)
